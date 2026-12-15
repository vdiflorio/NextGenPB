/*
 * Copyright (C) 2019-2025 Vincenzo Di Florio
 *
 * This file is part of NextGenPB.
 *
 * NextGenPB is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * NextGenPB is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with NextGenPB.  If not, see <http://www.gnu.org/licenses/>.
 */

#include "pb_membrane.h"
#include "readpdb.h"
#include "GetPot"

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>

// ============================================================================
//  Options
// ============================================================================

int
pb_membrane::parse_membrane_options (int argc, char **argv)
{
  int rank;
  MPI_Comm_rank (mpicomm, &rank);

  GetPot g (argc, argv);

  if (! g.search ("--prmfile")) {
    if (rank == 0)
      std::cerr << "ERROR: ngpb_membrane needs --prmfile <file> "
                << "(template: data/options_membrane.prm).\n";
    return 1;
  }

  optionsfilename = g.next ("");

  if (rank == 0)
    std::cout << "Selected parameters file: " << optionsfilename << std::endl;

  if (! std::ifstream (optionsfilename)) {
    if (rank == 0)
      std::cerr << "ERROR: cannot open the options file " << optionsfilename << '\n';
    return 1;
  }

  GetPot g2 (optionsfilename.c_str ());

  // --------------------------------------------------------------------------
  // Fixed by ngpb_membrane. The classic parser would read these; here they are
  // not options. Every field parse_options sets is set here or below, since
  // the shared code reads them and most have no default in the class.
  // --------------------------------------------------------------------------
  mesh_shape = MESH_SHAPE_MEM;   // the slab mesh, nothing else
  loc_refinement = 0;            // two-box refinement, no surface adaptation
  refine_atoms = 0;
  refine_box = 0;
  rand_center = 0;
  rand_seed = 0;
  aligned = 0;
  perfil1 = perfil2 = 0.9;       // not read by the slab mesh
  scale = scale_min = 0.0;       // scale is derived from scale_max
  n_grid = 0;
  len = 0.0;
  maxlevel = minlevel = unilevel = outlevel = 0; // set by build_own_domain
  scale_level = scale_level_min_box = 0;

  linearized = 1;                // linearized PBE only
  bc = 1;                        // Dirichlet on z-/z+ (electrodes); x, y periodic
  ion_size = 0.0;
  ion_size_pos = ion_size_neg = solvent_size = 0.0;
  per_species_sizes = false;
  nonuniform = false;
  ion_model.nu = 0.0;

  calc_potential_term = 0;
  calc_field_term = 0;
  surf_potential = 0;
  dataset_write = 0;
  calc_forces = 0;
  force_offset = 0.0;
  write_pqr = 0;
  name_pqr = "output.pqr";

  stern_layer_surf = 0;
  stern_layer = 2.0;
  cavity_filling = 0;
  cavity_vol_thresh = 11.4;
  coupling_mode = 1;             // legacy coupling: the NanoShaper box is
                                 // widened in xy around the domain (ns mode)

  newton_compress = 1;           // unused: no Newton
  newton_verbose = 0;
  newton_warm_start = 1;
  newton_inexact = 1;

  p4estfilename = "poisson_boltzmann_p4est";
  markerfilename = "poisson_boltzmann_marker_0";
  surffilename = "poisson_boltzmann_surface_0";

  // --------------------------------------------------------------------------
  // [input] -- the protein
  // --------------------------------------------------------------------------
  const std::string in_s = "input/";
  filetype = g2 ((in_s + "filetype").c_str (), "pqr");
  pqrfilename = g2 ((in_s + "filename").c_str (), "protein.pqr");
  radiusfilename = g2 ((in_s + "radius_file").c_str (), "radius.siz");
  chargefilename = g2 ((in_s + "charge_file").c_str (), "charge.crg");
  write_pqr = g2 ((in_s + "write_pqr").c_str (), 0);
  name_pqr = g2 ((in_s + "name_pqr").c_str (), "output.pqr");

  if (filetype != "pqr" && filetype != "pdb") {
    if (rank == 0)
      std::cerr << "ERROR: [input] filetype = " << filetype << ": use pqr or pdb.\n";
    return 1;
  }

  if (! std::ifstream (pqrfilename)) {
    if (rank == 0)
      std::cerr << "ERROR: cannot open the molecule file " << pqrfilename << '\n';
    return 1;
  }

  if (rank == 0)
    std::cout << "Selected molecule file:   " << pqrfilename << std::endl;

  // --------------------------------------------------------------------------
  // [membrane]
  // --------------------------------------------------------------------------
  const std::string mem_s = "membrane/";
  const std::string mode_str = g2 ((mem_s + "mode").c_str (), "ns");

  if (mode_str == "ns")
    membrane_mode = MEM_MODE_NS;
  else if (mode_str == "implicit")
    membrane_mode = MEM_MODE_IMPLICIT;
  else if (mode_str == "implicit_charged")
    membrane_mode = MEM_MODE_IMPLICIT_CHARGED;
  else {
    if (rank == 0)
      std::cerr << "ERROR: [membrane] mode = " << mode_str
                << ": use ns, implicit or implicit_charged.\n";
    return 1;
  }

  if (membrane_uses_lipids ()) {
    lipid_file = g2 ((mem_s + "lipid_file").c_str (), "lipids.pqr");
    lipid_filetype = g2 ((mem_s + "lipid_filetype").c_str (), "pqr");

    if (lipid_filetype != "pqr" && lipid_filetype != "pdb") {
      if (rank == 0)
        std::cerr << "ERROR: [membrane] lipid_filetype = " << lipid_filetype
                  << ": use pqr or pdb.\n";
      return 1;
    }

    if (! std::ifstream (lipid_file)) {
      if (rank == 0)
        std::cerr << "ERROR: cannot open the lipid file " << lipid_file << '\n';
      return 1;
    }
  } else {
    // implicit: no lipid file, the slab is given. Presence is probed with two
    // different defaults, since 0 is a legitimate membrane_center_z.
    auto is_set = [&g2] (const std::string &key) {
      return g2 (key.c_str (), 1.0) == g2 (key.c_str (), 2.0);
    };

    for (const char *key : {"cell_length_x", "cell_length_y",
                            "membrane_thickness", "membrane_center_z"})
      if (! is_set (mem_s + key)) {
        if (rank == 0)
          std::cerr << "ERROR: [membrane] mode = implicit needs " << key
                    << ": there are no lipids to derive the slab from.\n";
        return 1;
      }

    cell_length_x = g2 ((mem_s + "cell_length_x").c_str (), 0.0);
    cell_length_y = g2 ((mem_s + "cell_length_y").c_str (), 0.0);
    membrane_thickness = g2 ((mem_s + "membrane_thickness").c_str (), 0.0);
    membrane_center_z = g2 ((mem_s + "membrane_center_z").c_str (), 0.0);

    if (cell_length_x <= 0.0 || cell_length_y <= 0.0 || membrane_thickness <= 0.0) {
      if (rank == 0)
        std::cerr << "ERROR: cell_length_x, cell_length_y and membrane_thickness "
                  << "must be > 0.\n";
      return 1;
    }
  }

  applied_potential = g2 ((mem_s + "applied_potential").c_str (), 0.0);

  // --------------------------------------------------------------------------
  // [model]
  // --------------------------------------------------------------------------
  const std::string mod_s = "model/";
  e_in = g2 ((mod_s + "molecular_dielectric_constant").c_str (), 2.0);
  e_out = g2 ((mod_s + "solvent_dielectric_constant").c_str (), 80.0);
  ionic_strength = g2 ((mod_s + "ionic_strength").c_str (), 0.145);
  T = g2 ((mod_s + "T").c_str (), 298.15);
  calc_energy = g2 ((mod_s + "calc_energy").c_str (), 2);
  calc_coulombic = g2 ((mod_s + "calc_coulombic").c_str (), 1);
  atoms_write = g2 ((mod_s + "atoms_write").c_str (), 0);
  map_type = g2 ((mod_s + "map_type").c_str (), "vtu");
  potential_map = g2 ((mod_s + "potential_map").c_str (), 0);
  eps_map = g2 ((mod_s + "eps_map").c_str (), 0);

  if (ionic_strength < 0.0) {
    if (rank == 0)
      std::cerr << "ERROR: ionic_strength = " << ionic_strength << " M must be >= 0.\n";
    return 1;
  }

  // --------------------------------------------------------------------------
  // [mesh] -- the slab mesh
  // --------------------------------------------------------------------------
  const std::string mesh_s = "mesh/";
  scale_max = g2 ((mesh_s + "scale_max").c_str (), 2.0);
  nlev_mem = g2 ((mesh_s + "nlev_mem").c_str (), 2);
  nlev_sol = g2 ((mesh_s + "nlev_sol").c_str (), 4);

  if (scale_max <= 0.0 || nlev_mem < 1 || nlev_sol <= nlev_mem) {
    if (rank == 0)
      std::cerr << "ERROR: [mesh] needs scale_max > 0 and 1 <= nlev_mem < nlev_sol (got "
                << scale_max << ", " << nlev_mem << ", " << nlev_sol << ").\n";
    return 1;
  }

  // --------------------------------------------------------------------------
  // [surface]
  // --------------------------------------------------------------------------
  const std::string surf_s = "surface/";
  surf_type_num = g2 ((surf_s + "surface_type").c_str (), 0);
  surf_type = surf_type_num == 1 ? NS::skin : NS::ses;
  surf_param = g2 ((surf_s + "surface_parameter").c_str (), 1.4);
  num_threads = g2 ((surf_s + "number_of_threads").c_str (), 1);

  // --------------------------------------------------------------------------
  // [algorithm]
  // --------------------------------------------------------------------------
  const std::string alg_s = "algorithm/";
  linear_solver_name = g2 ((alg_s + "linear_solver").c_str (), "mumps");
  // Same default as the classic parser. -tol_w 0 is required with
  // -conv_cond 2: without it LIS stops after a few iterations on a
  // badly scaled criterion and reports success.
  linear_solver_options = g2 ((alg_s + "solver_options").c_str (),
                              "-p ssor -ssor_omega 0.51 -i cgs -tol 1.e-6 -print 2 -conv_cond 2 -tol_w 0");

  if (linear_solver_name != "mumps" && linear_solver_name != "lis") {
    if (rank == 0)
      std::cerr << "ERROR: [algorithm] linear_solver = " << linear_solver_name
                << ": use mumps or lis.\n";
    return 1;
  }

  const std::string pbc_mode_name = g2 ((alg_s + "pbc_mode").c_str (), "strong");

  if (pbc_mode_name == "strong")
    pbc_mode = PBC_STRONG;
  else if (pbc_mode_name == "mortar")
    pbc_mode = PBC_MORTAR;
  else {
    if (rank == 0)
      std::cerr << "ERROR: [algorithm] pbc_mode = " << pbc_mode_name
                << ": use strong or mortar.\n";
    return 1;
  }

  // The mortar system is indefinite: the iterative methods of LIS used here
  // are not meant for it.
  if (pbc_mode == PBC_MORTAR && linear_solver_name != "mumps") {
    if (rank == 0)
      std::cout << "NOTE: algorithm/linear_solver = " << linear_solver_name
                << " is ignored: pbc_mode = mortar is solved with MUMPS.\n";
    linear_solver_name = "mumps";
  }

  // --------------------------------------------------------------------------
  // Keys the file has and this parser did not read: either options of the
  // classic ngpb that do not apply here, or misspellings. Neither stops the
  // run, but both are reported, so that nothing is silently ignored.
  // --------------------------------------------------------------------------
  static const std::map<std::string, std::string> fixed_keys = {
    {"model/linearized", "ngpb_membrane solves the linearized PBE only"},
    {"model/bc_type", "z-/z+ are Dirichlet electrodes, x and y are periodic"},
    {"model/ion_size", "linearized PBE only"},
    {"model/ion_size_pos", "linearized PBE only"},
    {"model/ion_size_neg", "linearized PBE only"},
    {"model/solvent_size", "linearized PBE only"},
    {"mesh/mesh_shape", "the membrane slab mesh is the only mesh"},
    {"mesh/loc_refinement", "the slab mesh has no surface refinement"},
    {"surface/coupling_mode", "the legacy coupling is fixed"},
    {"surface/stern_layer_surf", "no Stern layer with a membrane yet"},
    {"surface/stern_layer_thickness", "no Stern layer with a membrane yet"},
    {"mesh/minlevel", "the levels come from scale_max, nlev_mem and nlev_sol"},
    {"mesh/maxlevel", "the levels come from scale_max, nlev_mem and nlev_sol"},
    {"model/surf_write", "writing the surface potential is not ported to ngpb_membrane yet"},
    {"membrane/enabled", "ngpb_membrane always has a membrane"},
    {"membrane/membrane_dielectric", "the membrane has the solute dielectric e_in in every mode"},
    {"membrane/stern_membrane", "no Stern layer with a membrane yet"},
    {"membrane/stern_membrane_d", "no Stern layer with a membrane yet"},
  };

  if (rank == 0) {
    for (const std::string &name : g2.unidentified_variables ()) {
      const auto it = fixed_keys.find (name);

      if (it != fixed_keys.end ())
        std::cout << "NOTE: " << name << " is ignored: " << it->second << ".\n";
      else
        std::cout << "WARNING: " << name << " is not an option of ngpb_membrane "
                  << "and is ignored (spelling? see data/options_membrane.prm).\n";
    }
  }

  return 0;
}

// ============================================================================
//  Lipids
// ============================================================================

void
pb_membrane::read_lipids ()
{
  lipid_atoms.clear ();
  pos_lipid_atoms.clear ();
  charge_lipid_atoms.clear ();
  r_lipid_atoms.clear ();

  if (lipid_filetype == "pqr") {
    std::ifstream f (lipid_file);

    if (! f)
      throw std::runtime_error ("read_lipids: cannot open " + lipid_file);

    NS::Atom a;

    while (f >> a)
      lipid_atoms.push_back (a);
  } else {
    read_pdb (lipid_file, lipid_atoms);
    load_radii (radiusfilename, lipid_atoms);
    load_charges (chargefilename, lipid_atoms);
  }

  for (const NS::Atom &a : lipid_atoms) {
    pos_lipid_atoms.push_back ({a.pos[0], a.pos[1], a.pos[2]});
    charge_lipid_atoms.push_back (a.charge);
    r_lipid_atoms.push_back (a.radius);
  }

  std::cout << "  Lipid atoms read     : " << lipid_atoms.size () << '\n';
}

void
pb_membrane::broadcast_lipid_vectors ()
{
  int rank;
  MPI_Comm_rank (mpicomm, &rank);

  int n = static_cast<int> (charge_lipid_atoms.size ());
  MPI_Bcast (&n, 1, MPI_INT, 0, mpicomm);

  pos_lipid_atoms.resize (n);
  charge_lipid_atoms.resize (n);
  r_lipid_atoms.resize (n);

  MPI_Bcast (pos_lipid_atoms.data (), n * 3, MPI_DOUBLE, 0, mpicomm);
  MPI_Bcast (charge_lipid_atoms.data (), n, MPI_DOUBLE, 0, mpicomm);
  MPI_Bcast (r_lipid_atoms.data (), n, MPI_DOUBLE, 0, mpicomm);

  // The residue id (chain + resNum) goes too: zero_boundary_residue_charges
  // groups atoms by it. Without it every atom on the other ranks would carry
  // AtomInfo's default id, all residues would collapse into one, and the
  // boundary zeroing would hit every lipid charge there.
  std::vector<int> resnum (n), chain_len (n);
  std::string chain_blob;

  if (rank == 0)
    for (int i = 0; i < n; ++i) {
      resnum[i] = lipid_atoms[i].ai.resNum;
      chain_len[i] = static_cast<int> (lipid_atoms[i].ai.chain.size ());
      chain_blob += lipid_atoms[i].ai.chain;
    }

  MPI_Bcast (resnum.data (), n, MPI_INT, 0, mpicomm);
  MPI_Bcast (chain_len.data (), n, MPI_INT, 0, mpicomm);

  int blob_size = static_cast<int> (chain_blob.size ());
  MPI_Bcast (&blob_size, 1, MPI_INT, 0, mpicomm);
  chain_blob.resize (blob_size);

  if (blob_size > 0)
    MPI_Bcast (&chain_blob[0], blob_size, MPI_CHAR, 0, mpicomm);

  lipid_atoms.resize (n);

  for (int i = 0, offset = 0; i < n; ++i) {
    NS::Atom &a = lipid_atoms[i];
    a.pos[0] = pos_lipid_atoms[i][0];
    a.pos[1] = pos_lipid_atoms[i][1];
    a.pos[2] = pos_lipid_atoms[i][2];
    a.charge = charge_lipid_atoms[i];
    a.radius = r_lipid_atoms[i];
    a.ai.resNum = resnum[i];
    a.ai.chain = chain_blob.substr (offset, chain_len[i]);
    offset += chain_len[i];
  }
}

std::vector<NS::Atom>
pb_membrane::build_ns_supercell () const
{
  // Protein plus the lipids of the central cell only: the xy periodicity is
  // imposed on the potential, not by replicating the geometry.
  std::vector<NS::Atom> supercell = atoms;
  supercell.insert (supercell.end (), lipid_atoms.begin (), lipid_atoms.end ());
  return supercell;
}

void
pb_membrane::trim_lipid_atoms ()
{
  // The lipids outside the xy domain went into NanoShaper so that the
  // membrane surface closes past the periodic faces; they are no sources.
  const double x_lo = l_cr[0], x_hi = r_cr[0];
  const double y_lo = l_cr[1], y_hi = r_cr[1];

  std::vector<NS::Atom> kept;
  kept.reserve (lipid_atoms.size ());

  for (const NS::Atom &a : lipid_atoms)
    if (a.pos[0] >= x_lo && a.pos[0] <= x_hi && a.pos[1] >= y_lo && a.pos[1] <= y_hi)
      kept.push_back (a);

  int rank;
  MPI_Comm_rank (mpicomm, &rank);

  if (rank == 0)
    std::cout << "  Lipid atoms in the xy domain: " << kept.size () << " of "
              << lipid_atoms.size () << '\n';

  lipid_atoms = std::move (kept);

  pos_lipid_atoms.clear ();
  charge_lipid_atoms.clear ();
  r_lipid_atoms.clear ();

  for (const NS::Atom &a : lipid_atoms) {
    pos_lipid_atoms.push_back ({a.pos[0], a.pos[1], a.pos[2]});
    charge_lipid_atoms.push_back (a.charge);
    r_lipid_atoms.push_back (a.radius);
  }
}

void
pb_membrane::zero_boundary_residue_charges ()
{
  // A residue with an atom within max radius + probe of the xy boundary loses
  // all its charges: a charge next to a periodic face would sit in a cut-off
  // copy of its own residue.
  if (lipid_atoms.empty ())
    return;

  const double x_lo = l_cr[0], x_hi = r_cr[0];
  const double y_lo = l_cr[1], y_hi = r_cr[1];

  double max_r = 0.0;

  for (const NS::Atom &a : lipid_atoms)
    max_r = std::max (max_r, static_cast<double> (a.radius));

  const double cutoff = max_r + surf_param;

  using res_id = std::pair<std::string, int>;
  std::set<res_id> boundary_res;

  for (const NS::Atom &a : lipid_atoms)
    if (a.pos[0] < x_lo + cutoff || a.pos[0] > x_hi - cutoff ||
        a.pos[1] < y_lo + cutoff || a.pos[1] > y_hi - cutoff)
      boundary_res.insert ({a.ai.chain, a.ai.resNum});

  std::size_t n_zeroed = 0;

  for (std::size_t i = 0; i < lipid_atoms.size (); ++i)
    if (boundary_res.count ({lipid_atoms[i].ai.chain, lipid_atoms[i].ai.resNum})) {
      lipid_atoms[i].charge = 0.0;
      charge_lipid_atoms[i] = 0.0;
      ++n_zeroed;
    }

  int rank;
  MPI_Comm_rank (mpicomm, &rank);

  if (rank == 0)
    std::cout << "  Boundary lipid residues zeroed: " << boundary_res.size ()
              << " (" << n_zeroed << " atoms, cutoff " << cutoff << " AA)\n";
}

void
pb_membrane::merge_lipid_charges_into_solute ()
{
  // The surviving charged lipid atoms become sources of the density map and
  // of the energies. Same on every rank: the lipid vectors are broadcast and
  // trimmed and zeroed deterministically.
  if (lipid_atoms.empty ())
    return;

  std::size_t n_added = 0;

  for (std::size_t i = 0; i < charge_lipid_atoms.size (); ++i)
    if (std::fabs (charge_lipid_atoms[i]) > 1.e-5) {
      pos_atoms.push_back (pos_lipid_atoms[i]);
      charge_atoms.push_back (charge_lipid_atoms[i]);

      // write_potential_on_atoms_fast indexes index_atoms like pos_atoms
      if (atoms_write == 1)
        index_atoms.push_back (static_cast<int> (index_atoms.size ()) + 1);

      ++n_added;
    }

  // net_charge came from the protein alone in create_mesh
  net_charge = std::accumulate (charge_atoms.begin (), charge_atoms.end (), 0.0);

  int rank;
  MPI_Comm_rank (mpicomm, &rank);

  if (rank == 0)
    std::cout << "  Charged lipid atoms added to the sources: " << n_added
              << ", net charge (protein + lipids) " << net_charge << " e\n";
}

// ============================================================================
//  Slab mesh
// ============================================================================

void
pb_membrane::build_own_domain ()
{
  int rank;
  MPI_Comm_rank (mpicomm, &rank);

  // Cubic box whose side is the smaller lipid patch extent in xy: the membrane
  // fills the xy face. In z the slab covers the membrane and the protein,
  // which may stand out of it.
  //
  // Levels. init_tmesh_mem_two_box refines two boxes and nothing else, so the
  // protein box is the finest region and `scale` refers to it:
  //   outlevel = maxlevel - nlev_sol   far solvent (uniform)
  //   scale_level + 1                  membrane box: the callback refines while
  //                                    level <= scale_level, so its cells end
  //                                    2^(nlev_mem-1) coarser than maxlevel
  //   maxlevel                         protein box
  auto by = [] (int d) {
    return [d] (const std::array<double, 3> &a, const std::array<double, 3> &b) {
      return a[d] < b[d];
    };
  };

  const auto mm_x = std::minmax_element (pos_atoms.begin (), pos_atoms.end (), by (0));
  const auto mm_y = std::minmax_element (pos_atoms.begin (), pos_atoms.end (), by (1));
  const auto mm_z = std::minmax_element (pos_atoms.begin (), pos_atoms.end (), by (2));
  const double maxradius = *std::max_element (r_atoms.begin (), r_atoms.end ());

  // Membrane extents (atom centres) and lipid radius. The implicit mode makes
  // them up from the parameters with radius 0, and the rest carries through.
  double x_lip_min, x_lip_max, y_lip_min, y_lip_max, z_lip_min, z_lip_max, maxrad_lip;

  if (membrane_uses_lipids ()) {
    const auto lx = std::minmax_element (pos_lipid_atoms.begin (), pos_lipid_atoms.end (), by (0));
    const auto ly = std::minmax_element (pos_lipid_atoms.begin (), pos_lipid_atoms.end (), by (1));
    const auto lz = std::minmax_element (pos_lipid_atoms.begin (), pos_lipid_atoms.end (), by (2));

    x_lip_min = (*lx.first)[0];
    x_lip_max = (*lx.second)[0];
    y_lip_min = (*ly.first)[1];
    y_lip_max = (*ly.second)[1];
    z_lip_min = (*lz.first)[2];
    z_lip_max = (*lz.second)[2];
    maxrad_lip = r_lipid_atoms.empty () ? 0.0
                 : *std::max_element (r_lipid_atoms.begin (), r_lipid_atoms.end ());
  } else {
    // No lipids: the slab is given, centred on the protein in xy.
    const double cx = 0.5 * ((*mm_x.first)[0] + (*mm_x.second)[0]);
    const double cy = 0.5 * ((*mm_y.first)[1] + (*mm_y.second)[1]);

    x_lip_min = cx - 0.5 * cell_length_x;
    x_lip_max = cx + 0.5 * cell_length_x;
    y_lip_min = cy - 0.5 * cell_length_y;
    y_lip_max = cy + 0.5 * cell_length_y;
    z_lip_min = membrane_center_z - 0.5 * membrane_thickness;
    z_lip_max = membrane_center_z + 0.5 * membrane_thickness;
    maxrad_lip = 0.0;
  }

  const double maxrad = std::max (maxradius, maxrad_lip);

  const double z_slab_bot = std::min ((*mm_z.first)[2], z_lip_min) - maxrad - 2.0 * prb_radius;
  const double z_slab_top = std::max ((*mm_z.second)[2], z_lip_max) + maxrad + 2.0 * prb_radius;
  const double z_slab_cc = 0.5 * (z_slab_top + z_slab_bot);

  // Minimum square enclosing the patch: (max + r) - (min - r). With lx != ly
  // the smaller side, so that the square stays inside the patch; the lipids
  // outside it are trimmed after NanoShaper.
  const double lip_lx = (x_lip_max + maxrad_lip) - (x_lip_min - maxrad_lip);
  const double lip_ly = (y_lip_max + maxrad_lip) - (y_lip_min - maxrad_lip);
  const double box_side = std::min (lip_lx, lip_ly);

  l_prot[0] = (*mm_x.first)[0] - maxradius - 2 * prb_radius;
  l_prot[1] = (*mm_y.first)[1] - maxradius - 2 * prb_radius;
  l_prot[2] = (*mm_z.first)[2] - maxradius - 2 * prb_radius;
  r_prot[0] = (*mm_x.second)[0] + maxradius + 2 * prb_radius;
  r_prot[1] = (*mm_y.second)[1] + maxradius + 2 * prb_radius;
  r_prot[2] = (*mm_z.second)[2] + maxradius + 2 * prb_radius;

  l_mem[0] = x_lip_min - maxrad - 2 * prb_radius;
  l_mem[1] = y_lip_min - maxrad - 2 * prb_radius;
  l_mem[2] = z_lip_min - maxrad - 2 * prb_radius;
  r_mem[0] = x_lip_max + maxrad + 2 * prb_radius;
  r_mem[1] = y_lip_max + maxrad + 2 * prb_radius;
  r_mem[2] = z_lip_max + maxrad + 2 * prb_radius;

  z_mem_bot = z_lip_min - maxrad_lip;
  z_mem_top = z_lip_max + maxrad_lip;

  cc[0] = 0.5 * (x_lip_max + x_lip_min);
  cc[1] = 0.5 * (y_lip_max + y_lip_min);
  cc[2] = z_slab_cc;

  for (int d = 0; d < 3; ++d) {
    ll[d] = cc[d] - box_side / 2.0;
    rr[d] = cc[d] + box_side / 2.0;
  }

  maxlevel = static_cast<int> (std::ceil (std::log2 (box_side * scale_max)));
  scale = static_cast<double> (1 << maxlevel) / box_side;
  unilevel = maxlevel - nlev_sol;
  outlevel = maxlevel - nlev_sol;
  minlevel = outlevel;
  scale_level = maxlevel - nlev_mem;
  scale_level_min_box = maxlevel;

  // Refinement slab: the whole box in xy, only z filters.
  l_c[0] = ll[0];
  r_c[0] = rr[0];
  l_c[1] = ll[1];
  r_c[1] = rr[1];
  l_c[2] = z_slab_bot;
  r_c[2] = z_slab_top;

  // NanoShaper box, on the grid.
  const int nxy = static_cast<int> ((box_side / 2.0) * scale + 0.5);
  const int nz = static_cast<int> ((z_slab_top - z_slab_cc) * scale + 0.5);
  l_cr[0] = cc[0] - nxy / scale;
  r_cr[0] = cc[0] + nxy / scale;
  l_cr[1] = cc[1] - nxy / scale;
  r_cr[1] = cc[1] + nxy / scale;
  l_cr[2] = z_slab_cc - nz / scale;
  r_cr[2] = z_slab_cc + nz / scale;

  if (rank == 0) {
    std::cout << "========== [ Membrane Domain ] =============\n";
    std::cout << "  Protein box [AA]  : x [" << l_prot[0] << ", " << r_prot[0]
              << "]  y [" << l_prot[1] << ", " << r_prot[1]
              << "]  z [" << l_prot[2] << ", " << r_prot[2] << "]\n";
    std::cout << "  Membrane box [AA] : x [" << l_mem[0] << ", " << r_mem[0]
              << "]  y [" << l_mem[1] << ", " << r_mem[1]
              << "]  z [" << l_mem[2] << ", " << r_mem[2] << "]\n";
    std::cout << "  Lipid patch [AA]  : lx = " << lip_lx << ", ly = " << lip_ly << '\n';

    if (membrane_is_box ())
      std::cout << "  Dielectric slab   : z [" << z_mem_bot << ", " << z_mem_top
                << "] AA, epsilon = e_in = " << e_in << '\n';

    std::cout << "  Box side [AA]     : " << box_side << '\n';
    std::cout << "  Outer box [AA]    : x [" << ll[0] << ", " << rr[0]
              << "]  y [" << ll[1] << ", " << rr[1]
              << "]  z [" << ll[2] << ", " << rr[2] << "]\n";
    std::cout << "  Slab z [AA]       : [" << z_slab_bot << ", " << z_slab_top << "]\n";
    std::cout << "  FEM domain [AA]   : x [" << l_cr[0] << ", " << r_cr[0]
              << "]  y [" << l_cr[1] << ", " << r_cr[1]
              << "]  z [" << l_cr[2] << ", " << r_cr[2] << "]\n";
    std::cout << "  scale_max = " << scale_max << ", scale = " << scale << " cells/AA\n";
    std::cout << "  Levels            : solvent " << outlevel << " < slab " << scale_level
              << " < protein " << maxlevel << '\n';

    if (outlevel >= scale_level || scale_level >= maxlevel)
      std::cerr << "  [ERROR] level hierarchy violated: check nlev_mem and nlev_sol\n";

    std::cout << "============================================\n\n";
  }

  simple_conn_num_vertices = 8;
  simple_conn_num_trees = 1;
  simple_conn_p = std::make_unique<double[]> (simple_conn_num_vertices * 3);
  simple_conn_t = std::make_unique<p4est_topidx_t[]> (simple_conn_num_vertices);

  const auto tmp_p = {ll[0], ll[1], ll[2],
                      rr[0], ll[1], ll[2],
                      ll[0], rr[1], ll[2],
                      rr[0], rr[1], ll[2],
                      ll[0], ll[1], rr[2],
                      rr[0], ll[1], rr[2],
                      ll[0], rr[1], rr[2],
                      rr[0], rr[1], rr[2]
                     };
  const auto tmp_t = {1, 2, 3, 4, 5, 6, 7, 8};

  std::copy (tmp_p.begin (), tmp_p.end (), simple_conn_p.get ());
  std::copy (tmp_t.begin (), tmp_t.end (), simple_conn_t.get ());

  for (int i = 0; i < 6; i++)
    bcells.push_back (std::make_pair (0, i));
}

void
pb_membrane::init_tmesh_mem_two_box ()
{
  init_tmesh_uniform (outlevel);

  auto refinement = [this] (tmesh_3d::quadrant_iterator q) -> int {
    const int level = static_cast<int> (q->the_quadrant->level);

    if (level >= maxlevel)
      return 0;

    for (int ii = 0; ii < 8; ++ii) {
      if (q->is_hanging (ii))
        continue;

      const double x = q->p (0, ii), y = q->p (1, ii), z = q->p (2, ii);

      if (x >= l_prot[0] && x <= r_prot[0] && y >= l_prot[1] && y <= r_prot[1]
          && z >= l_prot[2] && z <= r_prot[2])
        return 1;

      if (x >= l_mem[0] && x <= r_mem[0] && y >= l_mem[1] && y <= r_mem[1]
          && z >= l_mem[2] && z <= r_mem[2] && level <= scale_level)
        return 1;
    }

    return 0;
  };

  for (int i = 0; i < maxlevel; ++i) {
    tmsh.set_refine_marker (refinement);
    tmsh.refine (0, 1);
  }
}

// ============================================================================
//  Extension points
// ============================================================================

void
pb_membrane::before_markers ()
{
  eps_box_ = 4.0 * pi * e_0 * e_in * kb * T * Angs / (e * e);
}

void
pb_membrane::mark_node (p4est_gloidx_t g, double, double, double z, bool in_mol)
{
  // Box modes: a node outside the molecular surface but inside the slab takes
  // the solute dielectric and no ions (no ions in the hydrophobic core). The
  // slab spans the whole xy face, so only z filters.
  if (membrane_is_box () && ! in_mol && z >= z_mem_bot && z <= z_mem_top) {
    (*epsilon_nodes)[g] = eps_box_;
    (*reaction_nodes)[g] = 0.0;
  }
}

bool
pb_membrane::slab_plane_cut (tmesh_3d::quadrant_iterator &quadrant, int j,
                             double &frac, std::array<double,3> &normal) const
{
  // edge2nodes lists the lower corner first, so z2 - z1 = h > 0
  const double z1 = quadrant->p (2, edge2nodes[2 * j]);
  const double z2 = quadrant->p (2, edge2nodes[2 * j + 1]);
  bool cut = false;

  // Normals from low to high epsilon, as every other normal of the energy
  // sums: out of the membrane, into the solvent.
  if (z1 < z_mem_bot && z_mem_bot < z2) {
    frac = (z_mem_bot - z1) / (z2 - z1);
    normal = {0.0, 0.0, -1.0};
    cut = true;
  }

  if (z1 < z_mem_top && z_mem_top < z2) {
    frac = (z_mem_top - z1) / (z2 - z1);
    normal = {0.0, 0.0, 1.0};
    cut = true;
  }

  return cut;
}

void
pb_membrane::adjust_fractions (tmesh_3d::quadrant_iterator &quadrant,
                               std::array<double,12> &fraction)
{
  // Box modes: a z edge crossing a slab plane is cut there, analytically.
  // Without this bim3a would place the membrane at the midpoint of the edge,
  // an O(h) shift of the interface. A border cell takes its fractions from the
  // surface table, where adjust_surface_edges has already put the planes.
  if (! membrane_is_box () || marker[quadrant->get_forest_quad_idx ()] == 0.5)
    return;

  std::array<double,3> normal;

  for (int j : {8, 9, 10, 11}) // z edges, the only ones a horizontal plane cuts
    slab_plane_cut (quadrant, j, fraction[j], normal);
}

void
pb_membrane::add_rhs_sources (const fraction_fn &func_frac, const ordering &ord)
{
  if (! has_applied_potential ())
    return;

  int size, rank;
  MPI_Comm_size (mpicomm, &size);
  MPI_Comm_rank (mpicomm, &rank);

  if (rank == 0)
    std::cout << "  Applied potential [kT/e]: 0 below z = " << 0.5 * (z_mem_bot + z_mem_top)
              << " AA, " << applied_potential << " above; z- = 0, z+ = "
              << applied_potential << '\n';

  // The parents of a hanging node may be ghosts: fill the owned nodes, then
  // let the exchange bring the others.
  std::unique_ptr<distributed_vector> phi_bar = new_node_vector ();
  auto &data = phi_bar->get_owned_data ();
  const p4est_gloidx_t is = phi_bar->get_range_start ();
  const p4est_gloidx_t ie = phi_bar->get_range_end ();

  for (auto q = tmsh.begin_quadrant_sweep (); q != tmsh.end_quadrant_sweep (); ++q)
    for (int ii = 0; ii < 8; ++ii) {
      if (q->is_hanging (ii))
        continue;

      const p4est_gloidx_t g = q->gt (ii);

      if (g >= is && g < ie)
        data[static_cast<size_t> (g - is)] = phi_bar_at (q->p (2, ii));
    }

  if (size > 1)
    phi_bar->assemble (replace_op);

  // c phi is in the matrix; c phi_bar is known and goes to the right-hand
  // side, with the same fractions and the same ordering. Straight into *rhs:
  // the entries of nodes owned by other ranks reach them with its assemble ().
  bim3a_rhs_frac (tmsh, *reaction_nodes, *phi_bar, *rhs, func_frac, ord);
}

void
pb_membrane::extra_surface_cells (std::vector<int> &cells)
{
  // Box modes: every cell off the molecular surface whose corners carry an
  // epsilon jump, which border_quad does not know and the energy must visit.
  // Mostly the cells a slab plane crosses, but not only: a hanging corner
  // takes the mean of its parents, so a cell entirely on one side of a plane
  // has a jump when a coarser neighbour straddles it (about 200 cells at the
  // edge of the protein box on the test case). Corners are averaged as in
  // classifyCube_flux, so these are the cells where the energy finds fluxes.
  // The sweep goes by increasing index.
  if (! membrane_is_box ())
    return;

  for (auto q = tmsh.begin_quadrant_sweep (); q != tmsh.end_quadrant_sweep (); ++q) {
    if (marker[q->get_forest_quad_idx ()] == 0.5)
      continue;

    double emin = std::numeric_limits<double>::max ();
    double emax = std::numeric_limits<double>::lowest ();

    for (int i = 0; i < 8; ++i) {
      double eps = 0.0;

      if (! q->is_hanging (i))
        eps = (*epsilon_nodes)[q->gt (i)];
      else
        for (int j = 0; j < q->num_parents (i); ++j)
          eps += (*epsilon_nodes)[q->gparent (j, i)] / q->num_parents (i);

      emin = std::min (emin, eps);
      emax = std::max (emax, eps);
    }

    if (emax > emin)
      cells.push_back (q->get_forest_quad_idx ());
  }
}

void
pb_membrane::adjust_surface_edges (tmesh_3d::quadrant_iterator &quadrant, bool border,
                                   std::array<double,12> &frac,
                                   std::array<std::array<double,3>,12> &normal,
                                   unsigned &found, unsigned &analytic)
{
  if (! membrane_is_box ())
    return;

  // With the box at e_in the low-epsilon region is protein + slab, and the
  // epsilon jump of an edge is where it leaves that union. A NanoShaper
  // crossing inside the slab is not on the union boundary (solute meets
  // membrane, same epsilon): there the plane is. One outside the slab is, and
  // then the plane point is inside the protein. So on a z edge across a plane
  // the NanoShaper crossing is kept only when it falls outside the slab.
  const double zb = z_mem_bot, zt = z_mem_top;

  for (int j : {8, 9, 10, 11}) {
    double f;
    std::array<double,3> n;

    if (! slab_plane_cut (quadrant, j, f, n))
      continue;

    if (border && (found & (1u << j))) {
      const double z1 = quadrant->p (2, edge2nodes[2 * j]);
      const double z2 = quadrant->p (2, edge2nodes[2 * j + 1]);
      const double zc = z1 + frac[j] * (z2 - z1);

      if (zc < zb || zc > zt)
        continue;
    }

    frac[j] = f;
    normal[j] = n;
    found |= 1u << j;
    analytic |= 1u << j;
  }
}

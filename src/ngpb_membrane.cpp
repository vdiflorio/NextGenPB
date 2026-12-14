/*
 *  Copyright (C) 2019-2025 Carlo de Falco
 *  Copyright (C) 2020-2021 Martina Politi
 *  Copyright (C) 2021-2025 Vincenzo Di Florio
 *
 *  This program is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program. If not, see <https://www.gnu.org/licenses/>.
 */

// Driver of ngpb_membrane: the classic driver (poisson_boltzmann.cpp) cut down
// to the membrane case -- one mesh, the linearized equation, the legacy
// NanoShaper coupling -- plus the lipid and slab steps. When the classic
// driver changes, check whether the change belongs here too.

#include <mpi.h>

#include "pb_class.h"
#include "pb_membrane.h"
#include "readpdb.h"
#include "vtk_class.h"
#ifdef __GLIBC__
#include <malloc.h>
#endif

#include <cmath>

double crossings_t::start[3] = {0., 0., 0.};
double crossings_t::end[3] = {0., 0., 0.};

int_coord_t ray_cache_t::count_cache = 0;
int_coord_t ray_cache_t::count_new = 0;


int
main (int argc, char **argv)
{
  MPI_Init (&argc, &argv);

  MPI_Comm mpicomm = MPI_COMM_WORLD;
  int rank, size;

  MPI_Comm_rank (mpicomm, &rank);
  MPI_Comm_size (mpicomm, &size);

  pb_membrane pb;
  ray_cache_t ray_cache;

  if (pb.parse_membrane_options (argc, argv)) {
    MPI_Finalize ();
    return 1;
  }

  // --------------------------------------------------------------------------
  // Atoms: the protein, and the lipids unless the membrane is given by
  // parameters alone.
  // --------------------------------------------------------------------------
  if (rank == 0) {
    if (pb.filetype == "pdb") {
      std::cout << "Reading PDB file: " << pb.pqrfilename << std::endl;
      read_pdb (pb.pqrfilename, pb.atoms);
      load_radii (pb.radiusfilename, pb.atoms);
      load_charges (pb.chargefilename, pb.atoms);

      if (pb.write_pqr == 1) {
        write_pqr (pb.name_pqr, pb.atoms);
        std::cout << "Wrote PQR file: " << pb.name_pqr << std::endl;
      }
    } else {
      std::ifstream inputfile (pb.pqrfilename);
      pb.read_atoms_from_pqr (inputfile);
    }

    pb.read_atoms_from_class ();

    if (pb.membrane_uses_lipids ())
      pb.read_lipids ();
  }

  MPI_Barrier (mpicomm);

  if (size > 1) {
    pb.broadcast_vectors ();

    if (pb.membrane_uses_lipids ())
      pb.broadcast_lipid_vectors ();
  }

  MPI_Barrier (mpicomm);

  pb.create_mesh ();

  std::vector<double> ().swap (pb.r_atoms);

  // --------------------------------------------------------------------------
  // Molecular surface. In ns mode the lipids go through NanoShaper with the
  // protein, in a box widened in xy so that the membrane surface closes
  // outside the domain; the margin is a whole number of cells, so the
  // NanoShaper grid stays on the mesh nodes. The box modes build the surface
  // of the protein alone: the membrane is a dielectric box in create_markers.
  // --------------------------------------------------------------------------
  TIC ();

  if (rank == 0) {
    std::cout << "\n=== [ Building Surface with NanoShaper ] ===\n";

    if (pb.membrane_mode == pb_membrane::MEM_MODE_NS) {
      const int margin_cells = static_cast<int> (std::ceil (3.0 * pb.surf_param * pb.scale));
      const double margin = margin_cells / pb.scale;
      double l_cr_ns[3] = {pb.l_cr[0] - margin, pb.l_cr[1] - margin, pb.l_cr[2]};
      double r_cr_ns[3] = {pb.r_cr[0] + margin, pb.r_cr[1] + margin, pb.r_cr[2]};

      std::cout << "  NanoShaper box widened in xy by " << margin << " AA ("
                << margin_cells << " cells)\n";

      auto ns_atoms = pb.build_ns_supercell ();
      std::cout << "  Atoms passed to NanoShaper: " << ns_atoms.size () << '\n';
      ray_cache.init_analytical_surf_ns (ns_atoms, pb.surf_type, pb.surf_param,
                                         pb.stern_layer, pb.num_threads,
                                         l_cr_ns, r_cr_ns, pb.scale);
    } else {
      ray_cache.init_analytical_surf_ns (pb.atoms, pb.surf_type, pb.surf_param,
                                         pb.stern_layer, pb.num_threads,
                                         pb.l_cr, pb.r_cr, pb.scale);
    }

    std::vector<NS::Atom> ().swap (pb.atoms);
    std::cout << "\n============================================\n";
  }

  TOC ("Building Surface with NanoShaper");

  // Deterministic from l_cr/r_cr: every rank runs them on its own copy.
  if (pb.membrane_uses_lipids ()) {
    pb.trim_lipid_atoms ();
    pb.zero_boundary_residue_charges ();
    pb.merge_lipid_charges_into_solute ();
  }

  MPI_Barrier (mpicomm);

  // --------------------------------------------------------------------------
  // Mesh
  // --------------------------------------------------------------------------
  TIC ();

  if (rank == 0)
    std::cout << "\n============ [ Building Grid ] =============\n";

  pb.init_tmesh_mem_two_box ();

  {
    int local_nodes = pb.tmsh.num_local_nodes ();
    int local_quads = pb.tmsh.num_local_quadrants ();
    std::vector<int> all_nodes, all_quads;

    if (rank == 0) {
      all_nodes.resize (size);
      all_quads.resize (size);
    }

    MPI_Gather (&local_nodes, 1, MPI_INT, all_nodes.data (), 1, MPI_INT, 0, mpicomm);
    MPI_Gather (&local_quads, 1, MPI_INT, all_quads.data (), 1, MPI_INT, 0, mpicomm);

    if (rank == 0) {
      for (int r = 0; r < size; ++r)
        std::cout << "  [Rank " << r << "] Local nodes     : " << all_nodes[r] << '\n'
                  << "  [Rank " << r << "] Local quadrants : " << all_quads[r] << '\n';

      std::cout << "  [Global] Total nodes     : " << pb.tmsh.num_global_nodes () << '\n'
                << "  [Global] Total quadrants : " << pb.tmsh.num_global_quadrants () << '\n'
                << "============================================\n";
    }
  }

  TOC ("Building Grid");

  // The strong PBC folds node by node: the two faces of each periodic pair
  // must carry the same quadrants, or some nodes would have no partner.
  TIC ();

  if (rank == 0)
    std::cout << "\n======== [ PBC Face Balancing ] ============\n";

  pb.ensure_pbc_face_conformity ();

  if (rank == 0)
    std::cout << "============================================\n";

  TOC ("PBC face balancing");

  // --------------------------------------------------------------------------
  // Coefficients, surface table, sources
  // --------------------------------------------------------------------------
  TIC ();

  if (rank == 0)
    std::cout << "\n========= [ Building Epsilon Map ] =========\n";

  pb.create_markers (ray_cache);

  if (rank == 0)
    std::cout << "============================================\n";

  TOC ("create element markers");

  if (rank == 0 && ray_cache.ns) {
    ray_cache.ns->clean ();
#ifdef __GLIBC__
    malloc_trim (0);
#endif
  }

  TIC ();
  pb.build_surface_table (ray_cache);
  ray_cache.free_surface_data ();
  TOC ("build surface table");

  TIC ();

  if (rank == 0)
    std::cout << "\n========= [ Creating Density Map ] =========\n";

  pb.create_density_map (ray_cache);

  if (rank == 0)
    std::cout << "============================================\n";

  TOC ("create density map");

  // --------------------------------------------------------------------------
  // Linear system
  // --------------------------------------------------------------------------
  TIC ();

  if (rank == 0)
    std::cout << "\n========== [ Assembling Matrices ] =========\n";

  pb.assemple_system_matrix (ray_cache);

  if (rank == 0)
    std::cout << "============================================\n";

  TOC ("Assemble system matrix");

  MPI_Barrier (mpicomm);

  TIC ();

  if (pb.linear_solver_name == "mumps") {
    if (rank == 0)
      std::cout << "\n== [ Starting numerical solution using MUMPS ] ==\n";

    pb.mumps_compute_electric_potential (ray_cache);
  } else {
    if (rank == 0)
      std::cout << "\n== [ Starting numerical solution using LIS ] ==\n";

    pb.lis_compute_electric_potential (ray_cache);
  }

  if (rank == 0)
    std::cout << "============================================\n";

  TOC ("Compute numerical solution");

  // --------------------------------------------------------------------------
  // Post-processing
  // --------------------------------------------------------------------------
  if (pb.atoms_write == 1) {
    TIC ();
    pb.write_potential_on_atoms_fast ();
    TOC ("Write potential on atoms")
  }

  if (pb.calc_energy > 0) {
    TIC ();
    pb.energy_pot_field (ray_cache);
    TOC ("Compute energy")
  }

  if (pb.map_type == "oct") {
    if (pb.potential_map == 1) {
      TIC ();
      pb.export_potential_map (ray_cache);
      TOC ("export potential map");
    }

    if (pb.eps_map == 1) {
      TIC ();
      pb.export_tmesh (ray_cache);
      TOC ("export epsilon map");
    }
  } else if (pb.map_type == "vtu") {
    std::vector<std::string> fieldNames;
    std::vector<std::string> baseNames;
    VTKWriter vtk ("");

    if (pb.potential_map == 1) {
      TIC ();
      std::string fieldname = "phi";
      fieldNames.push_back (fieldname);
      baseNames.push_back ("potential_map");
      vtk.setBaseName ("potential_map", rank);
      vtk.writeFieldVtuBinary (pb.tmsh, *pb.phi, fieldname);
      TOC ("export potential map");
    }

    if (pb.eps_map == 1) {
      TIC ();
      std::string fieldname = "eps";
      fieldNames.push_back (fieldname);
      baseNames.push_back ("eps_map");
      vtk.setBaseName ("eps_map", rank);
      vtk.writeFieldVtuBinary (pb.tmsh, *pb.epsilon_nodes, fieldname);
      TOC ("export epsilon map");
    }

    MPI_Barrier (mpicomm);

    if (rank == 0 && (pb.potential_map == 1 || pb.eps_map == 1))
      vtk.createPvtuFile (fieldNames, baseNames, size);
  } else if (rank == 0)
    std::cout << "\nUnknown map_type = " << pb.map_type << " (use vtu or oct)" << std::endl;

  if (rank == 0) {
    std::cout << std::endl;
    print_timing_report ();
  }

  MPI_Barrier (mpicomm);
  MPI_Finalize ();

  return 0;
}

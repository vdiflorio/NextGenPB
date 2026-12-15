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

#ifndef PB_MEMBRANE_H
#define PB_MEMBRANE_H

#include "pb_class.h"

#include <array>
#include <cmath>
#include <map>
#include <string>
#include <vector>

// Solver of ngpb_membrane: a lipid membrane (explicit or implicit), periodic
// lateral faces and a transmembrane applied potential, on top of the classic
// solver. Everything it adds lives here and in pb_membrane.cpp / pb_pbc.cpp;
// it reaches the shared code only through the virtual extension points at the
// end of poisson_boltzmann, whose neutral defaults keep ngpb unchanged.
//
// It has its own options file (data/options_membrane.prm) and parser: one
// mesh (the membrane slab), the linearized equation only, and only the
// options that make sense with a membrane. The classic parse_options is never
// called, so every field it would set is set by parse_membrane_options.
struct pb_membrane : public poisson_boltzmann {
  using poisson_boltzmann::poisson_boltzmann;

  // --------------------------------------------------------------------------
  //  Options
  // --------------------------------------------------------------------------

  /// Reads the [input], [membrane], [mesh], [model], [surface], [algorithm]
  /// sections of the membrane options file. Returns non-zero on an error that
  /// prevents the run (missing file, invalid value).
  int
  parse_membrane_options (int argc, char **argv);

  /// How the membrane is represented.
  enum membrane_mode_t {
    MEM_MODE_NS = 0,          ///< Explicit lipids in the NanoShaper surface, dielectric e_in
    MEM_MODE_IMPLICIT,        ///< Uncharged dielectric box built from parameters
    MEM_MODE_IMPLICIT_CHARGED ///< Dielectric box from the lipid file + its point charges
  };
  membrane_mode_t membrane_mode = MEM_MODE_NS;

  /// True when the membrane comes from a lipid file (ns, implicit_charged).
  bool membrane_uses_lipids () const
  {
    return membrane_mode != MEM_MODE_IMPLICIT;
  }

  /// True when the membrane is a dielectric box (implicit, implicit_charged).
  bool membrane_is_box () const
  {
    return membrane_mode != MEM_MODE_NS;
  }

  // Slab geometry of MEM_MODE_IMPLICIT, which has no lipids to derive it from.
  // The membrane spans the whole xy face.
  double cell_length_x = 0.0;      ///< Unit cell length in x [AA]
  double cell_length_y = 0.0;      ///< Unit cell length in y [AA]
  double membrane_thickness = 0.0; ///< Dielectric slab thickness in z [AA]
  double membrane_center_z = 0.0;  ///< Dielectric slab centre in z [AA]

  /// Transmembrane applied potential [kT/e]: z- grounded, z+ at this value.
  /// Zero means no applied potential.
  double applied_potential = 0.0;

  bool has_applied_potential () const
  {
    return std::fabs (applied_potential) > 1.e-12;
  }

  /// Bulk potential of the bath on the side of z: the ions are in equilibrium
  /// with it, reaction term c (phi - phi_bar). The baths are split at the
  /// membrane midplane; inside the membrane c = 0 and the value has no effect.
  double phi_bar_at (double z) const
  {
    return z > 0.5 * (z_mem_bot + z_mem_top) ? applied_potential : 0.0;
  }

  // Lipid atoms (separate PQR/PDB file)
  std::string lipid_file;
  std::string lipid_filetype;
  std::vector<NS::Atom> lipid_atoms;
  std::vector<std::array<double, 3>> pos_lipid_atoms; ///< [AA]
  std::vector<double> charge_lipid_atoms;            ///< [e]
  std::vector<double> r_lipid_atoms;                 ///< [AA]

  // --------------------------------------------------------------------------
  //  Slab mesh
  // --------------------------------------------------------------------------

  /// Mesh-shape id of the membrane slab mesh; the only mesh of ngpb_membrane.
  static constexpr int MESH_SHAPE_MEM = 6;

  int nlev_mem = 2; ///< Membrane box cells stop at maxlevel - nlev_mem + 1
  int nlev_sol = 4; ///< Far-solvent cells stay at maxlevel - nlev_sol

  double l_prot[3], r_prot[3]; ///< Protein refinement box [AA]
  double l_mem[3], r_mem[3];   ///< Membrane refinement box [AA]

  // Dielectric slab of the box modes: the van der Waals envelope of the lipids
  // (centres +- radius), what the NanoShaper surface approximates in ns mode.
  // Not l_mem/r_mem, which carry the extra padding of a refinement box.
  double z_mem_bot = 0.0; ///< [AA]
  double z_mem_top = 0.0; ///< [AA]

  /// Two-box refinement: protein box to maxlevel, membrane box to
  /// scale_level + 1, the rest at outlevel. Replaces the classic
  /// init_tmesh_* calls of the driver.
  void
  init_tmesh_mem_two_box ();

  // --------------------------------------------------------------------------
  //  Lipids
  // --------------------------------------------------------------------------

  /// Rank 0: reads lipid_file into the lipid vectors.
  void
  read_lipids ();

  /// Lipid vectors, residue ids included, from rank 0 to every rank.
  void
  broadcast_lipid_vectors ();

  /// Protein + lipid atoms, the NanoShaper input of ns mode.
  std::vector<NS::Atom>
  build_ns_supercell () const;

  /// After NanoShaper: drops the lipid atoms outside the xy domain.
  void
  trim_lipid_atoms ();

  /// Zeroes the charges of the lipid residues that touch the xy boundary.
  void
  zero_boundary_residue_charges ();

  /// Appends the charged lipid atoms to the solute sources.
  void
  merge_lipid_charges_into_solute ();

  // --------------------------------------------------------------------------
  //  Periodic lateral faces (pb_pbc.cpp)
  // --------------------------------------------------------------------------
  //  The membrane is an infinite sheet, so x+- and y+- are always periodic;
  //  only z+- are Dirichlet. Two independent discretizations:
  //   strong  every right-face node is folded onto its left partner through
  //           the assembly ordering; needs the same quadrants on both faces
  //   mortar  the jump across each pair is orthogonal to a coarse grid of
  //           Lagrange multipliers; the faces may differ. The augmented system
  //           is an indefinite saddle point: MUMPS only.

  enum pbc_mode_t {
    PBC_STRONG = 0,
    PBC_MORTAR
  };
  pbc_mode_t pbc_mode = PBC_STRONG;

  /// Strong only: refines the face quadrants until the two faces of each
  /// periodic pair have the same quadrants. Collective; called by the driver
  /// after the mesh. The mortar leaves the mesh as it is.
  void
  ensure_pbc_face_conformity ();

  /// Diagnostic: counts the matching / mismatching face quadrants per pair.
  void
  check_pbc_face_conformity ();

  /// Right-face global node -> left-face global node, per pair, identical on
  /// every rank. The z+- (Dirichlet) planes are left out.
  void
  build_pbc_node_map ();

  /// pbc_canonical[g] = the node g collapses to (g itself off the right faces).
  void
  pbc_build_canonical ();

  /// Copies phi from each canonical node onto the nodes folded onto it.
  void
  pbc_apply_periodic_copy ();

  /// Prints the phi range on each periodic face (the two faces of a pair must
  /// carry the same values).
  void
  pbc_report_face_phi ();

  std::map<size_t, size_t> pbc_x_right_to_left; ///< face 1 -> face 0
  std::map<size_t, size_t> pbc_y_right_to_left; ///< face 3 -> face 2
  std::vector<p4est_gloidx_t> pbc_canonical;

  /// Multipliers of the two pairs, on the uniform grid of the coarsest cells.
  int
  mortar_num_dofs () const
  {
    const int nm = 1 << outlevel;
    return 2 * (nm + 1) * (nm + 1);
  }

  /// Appends this rank's share of C, C^T and of the identity on the pinned
  /// multipliers to the COO arrays of the augmented system. Multiplier k is
  /// row and column num_global_nodes + k; repeated entries are to be summed.
  void
  append_mortar_coo (std::vector<double> & vals, std::vector<int> & irow,
                     std::vector<int> & jcol, int base);

  /// The classic MUMPS solve with strong PBC, the augmented one with mortar.
  void
  mumps_compute_electric_potential (ray_cache_t & ray_cache) override;

  // --------------------------------------------------------------------------
  //  Extension points of poisson_boltzmann
  // --------------------------------------------------------------------------

  bool own_domain () const override { return true; }
  void build_own_domain () override;

  void mark_node (p4est_gloidx_t g, double x, double y, double z,
                  bool in_mol) override;

  void before_markers () override;

  void adjust_fractions (tmesh_3d::quadrant_iterator & quadrant,
                         std::array<double,12> & fraction) override;

  void extra_surface_cells (std::vector<int> & cells) override;
  void adjust_surface_edges (tmesh_3d::quadrant_iterator & quadrant, bool border,
                             std::array<double,12> & frac,
                             std::array<std::array<double,3>,12> & normal,
                             unsigned & found, unsigned & analytic) override;

  // Applied potential: the source c phi_bar.
  void add_rhs_sources (const fraction_fn & func_frac,
                        const ordering & ord) override;

  // PBC (pb_pbc.cpp); customize_bcs also sets the potential of z+.
  void before_assembly () override;
  const ordering & assembly_ordering () const override
  {
    return pbc_mode == PBC_STRONG ? pbc_ord_ : default_ord;
  }
  void customize_bcs (dirichlet_bcs3 & bcs) override;
  void after_dirichlet () override;
  void after_solve () override;

private:
  // Cut of z edge j by a slab plane: fraction from the lower corner and the
  // normal out of the membrane. False if the edge crosses no plane.
  bool slab_plane_cut (tmesh_3d::quadrant_iterator & quadrant, int j,
                       double & frac, std::array<double,3> & normal) const;

  // Dimensionless e_in, set by before_markers for mark_node: the box is at
  // the solute dielectric, like the lipids of ns mode.
  double eps_box_ = 0.0;

  // g -> pbc_canonical[g]; handed to every bim3a operator of the assembly.
  ordering pbc_ord_ = [this] (p4est_gloidx_t g) -> size_t {
    return static_cast<size_t> (pbc_canonical[g]);
  };
};

#endif // PB_MEMBRANE_H

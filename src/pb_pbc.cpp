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

// Periodic boundary conditions on the lateral faces x+- and y+- of the
// membrane slab mesh: strong enforcement (default) or mortar.
//
// Strong. The identification happens during assembly: pbc_canonical is handed to the
// bimpp operators as the row and column ordering, so a right-face node's
// contributions land directly on its left partner, and the ones aimed at rows
// owned by another rank are shipped by A->assemble() like any other shared
// node. The rows left empty by the fold are closed with an identity and their
// value is restored after the solve by pbc_apply_periodic_copy.
//
// Mortar. The assembly is the one of the free lateral faces; the solve adds
// Lagrange multipliers F that make the jump across each pair orthogonal to the
// bilinear hats psi of a uniform grid on the face:
//   [ A    C ] [phi]   [b]      C_ij = + int_left phi_i psi_j
//   [ C^T  0 ] [ F ] = [0]             - int_right phi_i psi_j
// Each face is integrated on its own quadrants, so the two faces of a pair
// need not match.
//
// Face numbering (bimpp): 0 x-, 1 x+, 2 y-, 3 y+, 4 z-, 5 z+.

#include "pb_membrane.h"

#include <mpi.h>
#include <mumps_class.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace
{
  // One periodic pair: left face, right face, its two tangential directions.
  struct pbc_pair {
    int face_left, face_right, d0, d1;
    const char *label;
  };

  const pbc_pair pbc_pairs[2] = {
    {0, 1, 1, 2, "x+-"},
    {2, 3, 0, 2, "y+-"}
  };
}

// ----------------------------------------------------------------------------
//  Face conformity
// ----------------------------------------------------------------------------

void
pb_membrane::ensure_pbc_face_conformity ()
{
  int size, rank;
  MPI_Comm_size (mpicomm, &size);
  MPI_Comm_rank (mpicomm, &rank);

  if (pbc_mode == PBC_MORTAR) {
    if (rank == 0)
      std::cout << "  [PBC mortar] matching faces not needed, mesh unchanged\n";
    return;
  }

  // face -> tangential directions, for the refinement marker
  std::map<int, std::pair<int,int>> face_dirs;
  for (auto const &p : pbc_pairs) {
    face_dirs[p.face_left]  = {p.d0, p.d1};
    face_dirs[p.face_right] = {p.d0, p.d1};
  }

  const double tol = 1e-10;

  // Face quadrants of this rank, 5 doubles each: c0min, c0max, c1min, c1max, level
  auto collect_local = [&] (int fi, int d0, int d1) {
    std::vector<double> buf;
    for (auto q = tmsh.begin_quadrant_sweep (); q != tmsh.end_quadrant_sweep (); ++q) {
      auto fn = q->ef (fi);
      if (fn.empty ()) continue;
      buf.push_back (q->p (d0, fn[0]));
      buf.push_back (q->p (d0, fn[1]));
      buf.push_back (q->p (d1, fn[0]));
      buf.push_back (q->p (d1, fn[2]));
      buf.push_back (static_cast<double> (q->the_quadrant->level));
    }
    return buf;
  };

  auto gather_to_0 = [&] (const std::vector<double> &local) {
    int local_n = static_cast<int> (local.size ());
    std::vector<int> counts (size, 0), displs (size, 0);
    MPI_Gather (&local_n, 1, MPI_INT, counts.data (), 1, MPI_INT, 0, mpicomm);
    std::vector<double> global;
    if (rank == 0) {
      for (int r = 1; r < size; ++r) displs[r] = displs[r-1] + counts[r-1];
      global.resize (static_cast<size_t> (displs[size-1] + counts[size-1]));
    }
    MPI_Gatherv (local.data (), local_n, MPI_DOUBLE,
                 global.data (), counts.data (), displs.data (), MPI_DOUBLE, 0, mpicomm);
    return global;
  };

  // True if quad ii of ib is strictly smaller than quad oj of ob and inside it.
  auto strictly_inside = [&] (size_t ii, const std::vector<double> &ib,
                              size_t oj, const std::vector<double> &ob) {
    double i_w = ib[ii*5+1] - ib[ii*5];
    double o_w = ob[oj*5+1] - ob[oj*5];
    if (i_w >= o_w - tol) return false;
    return ib[ii*5]   >= ob[oj*5]   - tol &&
           ib[ii*5+1] <= ob[oj*5+1] + tol &&
           ib[ii*5+2] >= ob[oj*5+2] - tol &&
           ib[ii*5+3] <= ob[oj*5+3] + tol;
  };

  int pass = 0;
  while (true) {
    // A face quad is marked when a quad of the opposite face lies strictly
    // inside it: the opposite side is finer there, so it must subdivide.
    std::vector<double> to_ref;   // {face, c0min, c0max, c1min, c1max} x n, rank 0

    for (auto const &p : pbc_pairs) {
      auto left_buf  = gather_to_0 (collect_local (p.face_left,  p.d0, p.d1));
      auto right_buf = gather_to_0 (collect_local (p.face_right, p.d0, p.d1));
      if (rank != 0) continue;

      size_t nl = left_buf.size () / 5;
      size_t nr = right_buf.size () / 5;

      for (size_t i = 0; i < nl; ++i)
        for (size_t j = 0; j < nr; ++j)
          if (strictly_inside (j, right_buf, i, left_buf)) {
            to_ref.push_back (static_cast<double> (p.face_left));
            to_ref.insert (to_ref.end (), {left_buf[i*5], left_buf[i*5+1],
                                           left_buf[i*5+2], left_buf[i*5+3]});
            break;
          }

      for (size_t j = 0; j < nr; ++j)
        for (size_t i = 0; i < nl; ++i)
          if (strictly_inside (i, left_buf, j, right_buf)) {
            to_ref.push_back (static_cast<double> (p.face_right));
            to_ref.insert (to_ref.end (), {right_buf[j*5], right_buf[j*5+1],
                                           right_buf[j*5+2], right_buf[j*5+3]});
            break;
          }
    }

    int n = (rank == 0) ? static_cast<int> (to_ref.size () / 5) : 0;
    MPI_Bcast (&n, 1, MPI_INT, 0, mpicomm);
    if (n == 0) break;

    to_ref.resize (static_cast<size_t> (n * 5), 0.0);
    MPI_Bcast (to_ref.data (), n * 5, MPI_DOUBLE, 0, mpicomm);

    using key5 = std::tuple<int,double,double,double,double>;
    std::set<key5> refine_set;
    for (int k = 0; k < n; ++k)
      refine_set.insert ({static_cast<int> (to_ref[k*5]), to_ref[k*5+1],
                          to_ref[k*5+2], to_ref[k*5+3], to_ref[k*5+4]});

    auto marker = [&] (tmesh_3d::quadrant_iterator q) -> int {
      for (auto const &[fi, dirs] : face_dirs) {
        auto fn = q->ef (fi);
        if (fn.empty ()) continue;
        auto [d0, d1] = dirs;
        key5 k {fi, q->p (d0, fn[0]), q->p (d0, fn[1]),
                    q->p (d1, fn[0]), q->p (d1, fn[2])};
        if (refine_set.count (k)) return 1;
      }
      return 0;
    };

    tmsh.set_refine_marker (marker);
    tmsh.refine (0, 1);
    ++pass;

    if (rank == 0)
      std::cout << "  [PBC balance] pass " << pass
                << ": refined " << n << " face quad(s)\n";
  }

  if (rank == 0) {
    if (pass == 0)
      std::cout << "  [PBC balance] faces already conforming\n";
    else
      std::cout << "  [PBC balance] conformity reached in " << pass << " pass(es)\n";
  }
}

void
pb_membrane::check_pbc_face_conformity ()
{
  int size, rank;
  MPI_Comm_size (mpicomm, &size);
  MPI_Comm_rank (mpicomm, &rank);

  auto collect_local = [&] (int face_idx, int d0, int d1) {
    std::vector<double> buf;
    for (auto q = tmsh.begin_quadrant_sweep (); q != tmsh.end_quadrant_sweep (); ++q) {
      auto fn = q->ef (face_idx);
      if (fn.empty ()) continue;
      buf.push_back (q->p (d0, fn[0]));
      buf.push_back (q->p (d0, fn[1]));
      buf.push_back (q->p (d1, fn[0]));
      buf.push_back (q->p (d1, fn[2]));
      buf.push_back (static_cast<double> (q->the_quadrant->level));
    }
    return buf;
  };

  auto gather_to_0 = [&] (const std::vector<double> &local) {
    int local_n = static_cast<int> (local.size ());
    std::vector<int> counts (size, 0), displs (size, 0);
    MPI_Gather (&local_n, 1, MPI_INT, counts.data (), 1, MPI_INT, 0, mpicomm);
    std::vector<double> global;
    if (rank == 0) {
      for (int r = 1; r < size; ++r) displs[r] = displs[r-1] + counts[r-1];
      global.resize (static_cast<size_t> (displs[size-1] + counts[size-1]));
    }
    MPI_Gatherv (local.data (), local_n, MPI_DOUBLE,
                 global.data (), counts.data (), displs.data (), MPI_DOUBLE, 0, mpicomm);
    return global;
  };

  for (auto const &p : pbc_pairs) {
    auto left_buf  = gather_to_0 (collect_local (p.face_left,  p.d0, p.d1));
    auto right_buf = gather_to_0 (collect_local (p.face_right, p.d0, p.d1));
    if (rank != 0)
      continue;

    using key4 = std::tuple<double, double, double, double>;
    std::map<key4, int> right_map;
    for (size_t i = 0; i + 5 <= right_buf.size (); i += 5)
      right_map[{right_buf[i], right_buf[i+1], right_buf[i+2], right_buf[i+3]}]
        = static_cast<int> (right_buf[i+4]);

    int n_match = 0, n_mismatch = 0;
    for (size_t i = 0; i + 5 <= left_buf.size (); i += 5) {
      key4 key {left_buf[i], left_buf[i+1], left_buf[i+2], left_buf[i+3]};
      auto it = right_map.find (key);
      if (it != right_map.end () && it->second == static_cast<int> (left_buf[i+4]))
        ++n_match;
      else
        ++n_mismatch;
    }

    std::cout << "  [PBC conformity] " << p.label << ": "
              << n_match << " matching, " << n_mismatch << " mismatching quadrant(s)\n";
  }
}

// ----------------------------------------------------------------------------
//  Node map and canonical ordering
// ----------------------------------------------------------------------------

void
pb_membrane::build_pbc_node_map ()
{
  int size, rank;
  MPI_Comm_size (mpicomm, &size);
  MPI_Comm_rank (mpicomm, &rank);

  // The z planes come from the mesh itself, not from l_cr/r_cr: on the slab
  // mesh those are a refined sub-box. A z+- edge node is Dirichlet, so it must
  // stay out of the maps: folding it would merge two penalty rows.
  double z_dir_min =  std::numeric_limits<double>::max ();
  double z_dir_max = -std::numeric_limits<double>::max ();
  for (auto q = tmsh.begin_quadrant_sweep (); q != tmsh.end_quadrant_sweep (); ++q)
    for (int ii = 0; ii < 8; ++ii) {
      if (q->is_hanging (ii)) continue;
      double z = q->p (2, ii);
      z_dir_min = std::min (z_dir_min, z);
      z_dir_max = std::max (z_dir_max, z);
    }
  if (size > 1) {
    MPI_Allreduce (MPI_IN_PLACE, &z_dir_min, 1, MPI_DOUBLE, MPI_MIN, mpicomm);
    MPI_Allreduce (MPI_IN_PLACE, &z_dir_max, 1, MPI_DOUBLE, MPI_MAX, mpicomm);
  }

  const double tol = 1e-10 * std::max ({r_cr[0] - l_cr[0], r_cr[1] - l_cr[1],
                                        r_cr[2] - l_cr[2]});

  // (t0, t1, global id) of the non-Dirichlet nodes of a face, 3 doubles each.
  auto collect_face_nodes = [&] (int face_idx, int d0, int d1) {
    std::vector<double> buf;
    std::set<size_t> seen;
    for (auto q = tmsh.begin_quadrant_sweep (); q != tmsh.end_quadrant_sweep (); ++q) {
      auto fn = q->ef (face_idx);
      if (fn.empty ()) continue;
      for (int fi : fn) {
        double z = q->p (2, fi);
        if (std::abs (z - z_dir_min) < tol || std::abs (z - z_dir_max) < tol)
          continue;
        auto gid = static_cast<size_t> (q->gt (fi));
        if (!seen.insert (gid).second)
          continue;
        buf.push_back (q->p (d0, fi));
        buf.push_back (q->p (d1, fi));
        buf.push_back (static_cast<double> (gid));
      }
    }
    return buf;
  };

  auto allgatherv = [&] (const std::vector<double> &local) {
    int local_n = static_cast<int> (local.size ());
    std::vector<int> counts (size, 0), displs (size, 0);
    MPI_Allgather (&local_n, 1, MPI_INT, counts.data (), 1, MPI_INT, mpicomm);
    for (int r = 1; r < size; ++r)
      displs[r] = displs[r - 1] + counts[r - 1];
    std::vector<double> global (static_cast<size_t> (displs[size - 1] + counts[size - 1]));
    MPI_Allgatherv (local.data (), local_n, MPI_DOUBLE,
                    global.data (), counts.data (), displs.data (), MPI_DOUBLE, mpicomm);
    return global;
  };

  if (rank == 0)
    std::cout << "  [PBC map] building node map...\n";

  std::map<size_t, size_t> *maps[2] = {&pbc_x_right_to_left, &pbc_y_right_to_left};

  for (int k = 0; k < 2; ++k) {
    auto const &p = pbc_pairs[k];
    auto &map_out = *maps[k];

    auto left_all  = allgatherv (collect_face_nodes (p.face_left,  p.d0, p.d1));
    auto right_all = allgatherv (collect_face_nodes (p.face_right, p.d0, p.d1));

    std::map<std::pair<double, double>, size_t> left_map;
    for (size_t i = 0; i + 3 <= left_all.size (); i += 3)
      left_map[{left_all[i], left_all[i + 1]}] = static_cast<size_t> (left_all[i + 2]);

    // A node shared by face quadrants of different ranks is reported by each
    // of them; every repeat resolves to the same partner, so the overwrite is
    // idempotent and only map_out.size () counts.
    int unmatched = 0;
    map_out.clear ();
    for (size_t i = 0; i + 3 <= right_all.size (); i += 3) {
      auto it = left_map.find ({right_all[i], right_all[i + 1]});
      if (it != left_map.end ())
        map_out[static_cast<size_t> (right_all[i + 2])] = it->second;
      else
        ++unmatched;
    }

    if (rank == 0) {
      std::cout << "  [PBC map] " << p.label << ": " << map_out.size () << " matched";
      if (unmatched > 0)
        std::cout << ", " << unmatched << " UNMATCHED (mesh not conforming?)";
      std::cout << '\n';
    }
  }
}

void
pb_membrane::pbc_build_canonical ()
{
  const size_t n_glob = static_cast<size_t> (tmsh.num_global_nodes ());

  pbc_canonical.resize (n_glob);
  for (size_t i = 0; i < n_glob; ++i)
    pbc_canonical[i] = static_cast<p4est_gloidx_t> (i);

  // y first, then x: a vertical-edge node (x = Lx, y = Ly) is a key in both
  // maps. The y pass sends it to (x = Lx, y = 0), itself a right-face node;
  // the x pass then follows that node's own target, down to the single
  // (x = 0, y = 0) corner.
  for (auto const &kv : pbc_y_right_to_left)
    pbc_canonical[kv.first] = static_cast<p4est_gloidx_t> (kv.second);
  for (auto const &kv : pbc_x_right_to_left)
    pbc_canonical[kv.first] = pbc_canonical[kv.second];

  int rank;
  MPI_Comm_rank (mpicomm, &rank);
  if (rank == 0) {
    size_t folded = 0;
    for (size_t i = 0; i < n_glob; ++i)
      if (pbc_canonical[i] != static_cast<p4est_gloidx_t> (i))
        ++folded;
    std::cout << "  [PBC strong] " << folded
              << " right-face nodes folded onto their left partner\n";
  }
}

// ----------------------------------------------------------------------------
//  After the solve
// ----------------------------------------------------------------------------

void
pb_membrane::pbc_apply_periodic_copy ()
{
  int size;
  MPI_Comm_size (mpicomm, &size);

  auto &data = phi->get_owned_data ();
  const p4est_gloidx_t phi_is = phi->get_range_start ();
  const p4est_gloidx_t phi_ie = phi_is + static_cast<p4est_gloidx_t> (data.size ());

  // Every target is canonical (pbc_canonical[l] == l), so no target is ever
  // overwritten and the order of the copies does not matter.
  if (size == 1) {
    for (p4est_gloidx_t r = phi_is; r < phi_ie; ++r)
      if (pbc_canonical[r] != r)
        data[static_cast<size_t> (r - phi_is)] =
          data[static_cast<size_t> (pbc_canonical[r] - phi_is)];
    return;
  }

  // The partner sits on the opposite face of the box, so it is not a ghost of
  // r. Only the canonical left nodes are needed, a few thousand values: one
  // Allreduce over that set, identical on every rank. Each node is owned by
  // exactly one rank, so the sum reconstructs the values exactly.
  std::vector<p4est_gloidx_t> targets;
  for (size_t i = 0; i < pbc_canonical.size (); ++i)
    if (pbc_canonical[i] != static_cast<p4est_gloidx_t> (i))
      targets.push_back (pbc_canonical[i]);
  std::sort (targets.begin (), targets.end ());
  targets.erase (std::unique (targets.begin (), targets.end ()), targets.end ());

  std::vector<double> buf (targets.size (), 0.0);
  for (size_t k = 0; k < targets.size (); ++k)
    if (targets[k] >= phi_is && targets[k] < phi_ie)
      buf[k] = data[static_cast<size_t> (targets[k] - phi_is)];
  MPI_Allreduce (MPI_IN_PLACE, buf.data (), static_cast<int> (buf.size ()),
                 MPI_DOUBLE, MPI_SUM, mpicomm);

  for (p4est_gloidx_t r = phi_is; r < phi_ie; ++r) {
    if (pbc_canonical[r] == r)
      continue;
    auto it = std::lower_bound (targets.begin (), targets.end (), pbc_canonical[r]);
    data[static_cast<size_t> (r - phi_is)] =
      buf[static_cast<size_t> (it - targets.begin ())];
  }
}

void
pb_membrane::pbc_report_face_phi ()
{
  int rank;
  MPI_Comm_rank (mpicomm, &rank);

  static const char *fname[4] = {"x-", "x+", "y-", "y+"};
  const auto &od = phi->get_owned_data ();
  const p4est_gloidx_t phi_is = phi->get_range_start ();
  const p4est_gloidx_t phi_ie = phi_is + static_cast<p4est_gloidx_t> (od.size ());

  if (rank == 0)
    std::cout << "  [PBC] face phi ranges:\n";

  for (int face = 0; face < 4; ++face) {
    double lmin =  std::numeric_limits<double>::max ();
    double lmax = -std::numeric_limits<double>::max ();
    for (auto q = tmsh.begin_quadrant_sweep (); q != tmsh.end_quadrant_sweep (); ++q)
      for (auto local_idx : q->ef (face)) {
        p4est_gloidx_t g = q->gt (local_idx);
        if (g >= phi_is && g < phi_ie) {
          double v = od[static_cast<size_t> (g - phi_is)];
          lmin = std::min (lmin, v);
          lmax = std::max (lmax, v);
        }
      }
    double gmin, gmax;
    MPI_Reduce (&lmin, &gmin, 1, MPI_DOUBLE, MPI_MIN, 0, mpicomm);
    MPI_Reduce (&lmax, &gmax, 1, MPI_DOUBLE, MPI_MAX, 0, mpicomm);
    if (rank == 0)
      std::cout << "    face " << fname[face] << "  phi=[" << gmin << ", " << gmax << "]\n";
  }
}

// ----------------------------------------------------------------------------
//  Mortar
// ----------------------------------------------------------------------------

void
pb_membrane::append_mortar_coo (std::vector<double> & vals, std::vector<int> & irow,
                                std::vector<int> & jcol, int base)
{
  int rank;
  MPI_Comm_rank (mpicomm, &rank);

  // The grid is the one of the coarsest cells on the mesh box (ll, rr), so
  // every face quadrant lies in one mortar cell. Not l_cr/r_cr: in z those
  // are the NanoShaper sub-box, off the mesh planes and short of z+-.
  const int nm = 1 << outlevel;
  const int nd = (nm + 1) * (nm + 1);
  const int n_phys = static_cast<int> (tmsh.num_global_nodes ());

  const auto cell_of = [&] (double a, double b, int d) {
    return static_cast<int> ((0.5 * (a + b) - ll[d]) / (rr[d] - ll[d]) * nm);
  };

  // Face quadrants in each z row of mortar cells, per face: nm of them means
  // that the row has no cell finer than the mortar.
  std::vector<int> n_quads (4 * nm, 0);
  for (auto q = tmsh.begin_quadrant_sweep (); q != tmsh.end_quadrant_sweep (); ++q)
    for (int face = 0; face < 4; ++face) {
      const auto &fn = q->ef (face);
      if (! fn.empty ())
        ++n_quads[face * nm + cell_of (q->p (2, fn[0]), q->p (2, fn[2]), 2)];
    }
  MPI_Allreduce (MPI_IN_PLACE, n_quads.data (), 4 * nm, MPI_INT, MPI_SUM, mpicomm);

  const auto row_is_coarse = [&] (int j) {
    for (int face = 0; face < 4; ++face)
      if (n_quads[face * nm + j] != nm)
        return false;
    return true;
  };

  // Multipliers pinned to zero:
  // - on the z+- edges of the grid, where phi is given;
  // - one per redundant row. Where the four faces are as coarse as the mortar
  //   the constraints are nodal, and along the four vertical edges the x and y
  //   ones close a loop: one of them follows from the others. Left in, it
  //   makes the augmented matrix singular; dropping it changes no constraint.
  std::vector<bool> pinned (2 * nd, false);
  int n_redundant = 0;
  for (int j1 = 0; j1 <= nm; ++j1) {
    if (j1 == 0 || j1 == nm) {
      for (int j0 = 0; j0 <= nm; ++j0)
        pinned[j1 * (nm + 1) + j0] = pinned[nd + j1 * (nm + 1) + j0] = true;
    } else if (row_is_coarse (j1 - 1) && row_is_coarse (j1)) {
      pinned[nd + j1 * (nm + 1)] = true;
      ++n_redundant;
    }
  }

  // int phi_i psi_j over [a, b] for the two FEM and the two mortar hats, both
  // linear there; s is the position in the mortar cell, in [0, 1].
  const auto mixed_mass = [&] (double a, double b, int d, int j, double m[2][2]) {
    const double hm = (rr[d] - ll[d]) / nm;
    const double sa = (a - ll[d]) / hm - j, sb = (b - ll[d]) / hm - j;
    const double psi[2][2] = {{1.0 - sa, 1.0 - sb}, {sa, sb}};
    for (int k = 0; k < 2; ++k) {
      m[0][k] = (b - a) / 6.0 * (2.0 * psi[k][0] + psi[k][1]);
      m[1][k] = (b - a) / 6.0 * (psi[k][0] + 2.0 * psi[k][1]);
    }
  };

  for (auto q = tmsh.begin_quadrant_sweep (); q != tmsh.end_quadrant_sweep (); ++q)
    for (int k = 0; k < 2; ++k) {
      auto const &p = pbc_pairs[k];
      for (int face : {p.face_left, p.face_right}) {
        // Face nodes: 0 (min,min), 1 (max,min), 2 (min,max), 3 (max,max).
        const auto &fn = q->ef (face);
        if (fn.empty ()) continue;

        const double a0 = q->p (p.d0, fn[0]), b0 = q->p (p.d0, fn[1]);
        const double a1 = q->p (p.d1, fn[0]), b1 = q->p (p.d1, fn[2]);
        const int j0 = cell_of (a0, b0, p.d0), j1 = cell_of (a1, b1, p.d1);
        double m0[2][2], m1[2][2];
        mixed_mass (a0, b0, p.d0, j0, m0);
        mixed_mass (a1, b1, p.d1, j1, m1);

        const double sign = (face == p.face_left) ? 1.0 : -1.0;

        for (int i = 0; i < 4; ++i) {
          // A hanging node is the average of its parents, as in the operators
          // of bimpp. The z+- nodes stay in: their rows are dominated by the
          // Dirichlet penalty, and C^T must see the whole trace of phi.
          const bool hanging = q->is_hanging (fn[i]);
          const int n_par = hanging ? q->num_parents (fn[i]) : 1;

          for (int e1 = 0; e1 < 2; ++e1)
            for (int e0 = 0; e0 < 2; ++e0) {
              const int dof = k * nd + (j1 + e1) * (nm + 1) + j0 + e0;
              if (pinned[dof]) continue;

              const double v = sign * m0[i % 2][e0] * m1[i / 2][e1] / n_par;
              for (int pp = 0; pp < n_par; ++pp) {
                const int g = static_cast<int> (hanging ? q->gparent (pp, fn[i])
                                                        : q->gt (fn[i]));
                irow.push_back (g + base);
                jcol.push_back (n_phys + dof + base);
                vals.push_back (v);
                irow.push_back (n_phys + dof + base);
                jcol.push_back (g + base);
                vals.push_back (v);
              }
            }
        }
      }
    }

  if (rank == 0) {
    for (int dof = 0; dof < 2 * nd; ++dof)
      if (pinned[dof]) {
        irow.push_back (n_phys + dof + base);
        jcol.push_back (n_phys + dof + base);
        vals.push_back (1.0);
      }

    std::cout << "  [PBC mortar] " << nm << "x" << nm << " cells per face, "
              << 2 * nd << " multipliers, pinned: " << 4 * (nm + 1)
              << " on z+-, " << n_redundant << " redundant\n"
              << "  [PBC mortar] augmented system: " << n_phys + 2 * nd << " unknowns\n";
  }
}

void
pb_membrane::mumps_compute_electric_potential (ray_cache_t & ray_cache)
{
  if (pbc_mode == PBC_STRONG) {
    poisson_boltzmann::mumps_compute_electric_potential (ray_cache);
    return;
  }

  // The classic solve with the multipliers appended after the last node: they
  // are owned by the last rank, so every node keeps its global index.
  int rank, size;
  MPI_Comm_size (mpicomm, &size);
  MPI_Comm_rank (mpicomm, &rank);

  mumps mumps_solver;
  const int base = mumps_solver.get_index_base ();
  const int n_mortar = mortar_num_dofs ();

  std::vector<double> vals;
  std::vector<int> irow, jcol;
  for (int ii = A->range_start (); ii < A->range_end (); ++ii) {
    for (const auto & [col, val] : (*A)[ii]) {
      irow.push_back (ii + base);
      jcol.push_back (col + base);
      vals.push_back (val);
    }
    (*A)[ii].clear ();
  }
  A.reset ();

  // MUMPS sums repeated entries, within a rank and across ranks.
  append_mortar_coo (vals, irow, jcol, base);

  const auto & b = rhs->get_owned_data ();
  distributed_vector rhs_aug (static_cast<int> (b.size ())
                              + (rank == size - 1 ? n_mortar : 0), mpicomm);
  std::copy (b.begin (), b.end (), rhs_aug.get_owned_data ().begin ());
  rhs.reset ();

  mumps_solver.set_lhs_distributed ();
  mumps_solver.set_distributed_lhs_structure (tmsh.num_global_nodes () + n_mortar,
                                              irow, jcol);
  mumps_solver.set_distributed_lhs_data (vals);
  mumps_solver.set_rhs_distributed (rhs_aug);

  std::cout << "mumps_solver.analyze () = " << mumps_solver.analyze () << std::endl;
  std::cout << "mumps_solver.factorize () = " << mumps_solver.factorize () << std::endl;
  std::cout << "mumps_solver.solve () = " << mumps_solver.solve () << std::endl;

  {
    const distributed_vector sol = mumps_solver.get_distributed_solution ();
    phi = new_node_vector ();
    auto & od = phi->get_owned_data ();
    const int is = phi->get_range_start ();

    for (std::size_t i = 0; i < od.size (); ++i)
      od[i] = sol[is + i];
  }

  after_solve ();

  if (size > 1)
    phi->assemble (replace_op);

  mumps_solver.cleanup ();
}

// ----------------------------------------------------------------------------
//  Extension points of poisson_boltzmann
// ----------------------------------------------------------------------------

void
pb_membrane::before_assembly ()
{
  if (pbc_mode == PBC_MORTAR)
    return;

  check_pbc_face_conformity ();
  build_pbc_node_map ();
  pbc_build_canonical ();
}

void
pb_membrane::customize_bcs (dirichlet_bcs3 &bcs)
{
  // Only z+- stay Dirichlet: the lateral faces are periodic.
  bcs.erase (std::remove_if (bcs.begin (), bcs.end (),
                             [] (const auto &b) { return std::get<1> (b) < 4; }),
             bcs.end ());

  // Applied potential: z- stays grounded, z+ takes it.
  if (has_applied_potential ()) {
    const double v = applied_potential;

    for (auto &b : bcs)
      if (std::get<1> (b) == 5)
        std::get<2> (b) = [v] (double, double, double) { return v; };
  }
}

void
pb_membrane::after_dirichlet ()
{
  if (pbc_mode == PBC_MORTAR)
    return;

  // The ordering folded every right-face node r onto canonical[r] on rows and
  // columns alike, so row r and column r are both empty and A is singular.
  // Close the row with an identity, phi_r = 0, and restore the real value with
  // pbc_apply_periodic_copy after the solve.
  //
  // Not with the constraint row phi_r - phi_l = 0: its -1 in column l has no
  // symmetric counterpart (column r stays empty), A becomes non-symmetric and
  // CG, which LIS may legitimately run on this otherwise symmetric system,
  // returns garbage on phi_r. The identity keeps A symmetric.
  const int rs = A->range_start (), re = A->range_end ();
  for (int r = rs; r < re; ++r) {
    if (pbc_canonical[r] == r)
      continue;
    (*A)[r][r] = 1.0;
    (*rhs)[r]  = 0.0;
  }
}

void
pb_membrane::after_solve ()
{
  // The folded rows were solved as phi_r = 0; fill in their real value before
  // the ghost exchange that follows this hook.
  if (pbc_mode == PBC_STRONG)
    pbc_apply_periodic_copy ();

  pbc_report_face_phi ();
}

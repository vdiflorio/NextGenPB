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

#ifndef RAYTRACER_H
#define RAYTRACER_H

#include <map>
#include <set>
#include <unordered_map>
#include <vector>
#include <array>
#include <cstdint>
#include <mpi.h>
#include <nanoshaper.h>

#include "json.hpp"
#include "serialize.h"

using int_coord_t = unsigned long long int;

class tmesh_3d;

struct
  ray_cache_t {

  rays_t rays; // crossings of each ray, one map per direction
  bool aligned_mode = false;
  NS::PBAlignedSurfaceData aligned_surface;
  // Tolerance, as a fraction of h, for a PB node to sit on the NanoShaper
  // lattice in vertex_color and aligned_edge_crossings. NanoShaper rebuilds
  // the grid from the box, so its lattice can be off the PB nodes by a small
  // fraction of a cell; a wrong grid (other h, half-cell shift) is off by more
  // and stops the run.
  double aligned_tol = 1.e-2;

  // Filled by scatter_aligned_surface, then read by vertex_color and
  // aligned_edge_crossings in place of aligned_surface. Only vertices with
  // colour != 0 and edges with crossings are stored.
  bool use_local_maps = false;
  std::unordered_map<int64_t, uint8_t> local_vertex_colors;
  std::array<std::unordered_map<int64_t, std::vector<NS::PBEdgeCrossing>>, 3> local_edge_crossings;

  static int_coord_t count_cache;
  static int_coord_t count_new;
  int count_new_dir[3] = {0, 0, 0};
  int count_cache_dir[3] = {0, 0, 0};
  int count = 0;
  std::unique_ptr<NS::NanoShaper> ns;
  double l_c[3] = {0, 0, 0};
  double r_c[3] = {0, 0, 0};
  double ns_h = 0.0; // legacy: NanoShaper grid step 1/scale, rays on l_c + i ns_h
  int num_req_rays[3] = {0, 0, 0};
  std::array<std::set<std::array<double, 2>, map_compare>, 3> rays_list; // rays requested on this rank, cast by fill_cache
  bool data_freed = false;

  crossings_t &
  operator () (double x0, double x1, unsigned dir = 1);

  void
  fill_cache ();

  void
  init_analytical_surf (const std::vector<NS::Atom> & atoms, const NS::surface_type & surf_type,
                        const double & surf_param, const double & stern_layer, const unsigned & num_threads,const std::string* configFile=nullptr);

  void
  init_analytical_surf_ns (const std::vector<NS::Atom> & atoms, const NS::surface_type & surf_type,
                           const double & surf_param, const double & stern_layer, const unsigned & num_threads,
                           double* l_cr, double* r_cr, double scale,const std::string* configFile=nullptr);

  void
  init_aligned_surface_ns (const std::vector<NS::Atom> & atoms, const NS::surface_type & surf_type,
                           const double & surf_param, const double & stern_layer, const unsigned & num_threads,
                           double* l_cr, double* r_cr, double scale, const std::string* configFile=nullptr,
                           bool do_triangulate=false, bool cavity_fill=false, double cavity_vol=11.4);

  void
  scatter_aligned_surface (tmesh_3d& tmsh);

  // Surface crossings of the grid lines, collected on rank 0 and sent to all
  // ranks: aligned from edge_crossings, legacy from the rays of colourGrid,
  // only on the grid segments with an odd number of crossings (end colours
  // differ), as the aligned marching cubes.
  std::vector<std::array<double, 3>>
  surface_points () const;

  int
  vertex_color (double x, double y, double z) const;

  void
  aligned_edge_crossings (unsigned dir, double x1, double x2,
                          const std::array<double, 2>& ray,
                          std::vector<NS::PBEdgeCrossing>& crossings) const;

  // Surface crossing of the PB edge [x1,x2], frac = (p - x1)/(x2 - x1) in
  // [0,1]; false if the edge has none. Crossings up to aligned_tol*|x2-x1|
  // outside the edge count: where the surface passes through a node,
  // NanoShaper can put the vertex just beyond it.
  bool
  aligned_edge_crossing (unsigned dir, double x1, double x2,
                         const std::array<double, 2>& ray,
                         NS::PBEdgeCrossing& crossing, double& frac) const;

  // All but grid, still read by write_ns_vert_potential.
  void
  free_surface_data ();

  void
  compute_ns_inters (crossings_t & ct);

  std::vector<unsigned char>
  write_map (const std::map<std::array<double, 2>, crossings_t, map_compare>& container);

  void
  read_map (const std::vector<unsigned char>& data,
            std::map<std::array<double, 2>, crossings_t, map_compare>& container);

  std::vector<unsigned char>
  write_ct (const crossings_t& ct);

  void
  read_ct (const std::vector<unsigned char>& data, crossings_t& ct);
};

#endif //RAYTRACER_H

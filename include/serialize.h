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

#ifndef SERIALIZE_H
#define SERIALIZE_H

#include <algorithm>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
#include <set>
#include "raytracer.h"

namespace serialize
{
//! Bytes of a vector of a trivial type T, e.g. for an MPI message.
template <class T>
std::vector<unsigned char>
write (const std::vector<T>& container)
{
  static_assert (std::is_trivial<T>::value,
                 "Cannot serialize vector of this type");

  size_t numel = container.size ();
  size_t size = sizeof (T) * numel;
  std::vector<unsigned char> res (size, 0);

  std::copy (container.begin (), container.end (),
             reinterpret_cast<T*> (res.data ()));

  return res;
}

//! Inverse of write: container gets the elements stored in data.
template <class T>
void
read (const std::vector<unsigned char>& data,
      std::vector<T> &container)
{
  static_assert (std::is_trivial<T>::value,
                 "Cannot serialize vector of this type");

  size_t size = sizeof (T);
  size_t numel = data.size () * sizeof (unsigned char) / size;
  container.resize (numel);

  std::copy (data.begin (), data.end (),
             reinterpret_cast<unsigned char*> (container.data ()));
}

//! Bytes of a map of trivial types F, S: all the keys, then all the values.
template <class F, class S>
std::vector<unsigned char>
write (const std::map<F,S>& container)
{
  static_assert (std::is_trivial<F>::value
                 && std::is_trivial<S>::value,
                 "Cannot serialize map of this type");
  size_t numel = container.size ();
  size_t size = (sizeof (F) + sizeof (S)) * numel;
  std::vector<unsigned char> res (size, 0);

  auto destf = reinterpret_cast<F*> (res.data ());

  for (auto ii = container.begin ();
       ii != container.end (); ++ii, ++destf)
    *destf = ii->first;

  auto dests = reinterpret_cast<S*> (destf);

  for (auto ii = container.begin ();
       ii != container.end (); ++ii, ++dests)
    *dests = ii->second;

  return res;
}

//! Inverse of write for a map. container must be empty and C must order the
//! keys as write stored them, since the values follow the order of the keys.
template <class F, class S, class C>
void
read (const std::vector<unsigned char>& data,
      std::map<F,S,C> &container)
{
  static_assert (std::is_trivial<F>::value
                 && std::is_trivial<S>::value,
                 "Cannot serialize map of this type");

  size_t size = (sizeof (F) + sizeof (S));
  size_t numel = data.size () * sizeof (unsigned char) / size;

  auto destf = reinterpret_cast<const F*> (data.data ());

  for (auto ii = 0; ii < numel; ++ii, ++destf)
    container[*destf];

  auto dests = reinterpret_cast<const S*> (destf);

  for (auto ii = container.begin ();
       ii != container.end (); ++ii, ++dests)
    ii->second = *dests;
}

//! Bytes of a vector of N maps: N and the N map sizes as size_t, then each
//! map as write stores it.
template <class F, class S, class C>
std::vector<unsigned char>
write (const std::vector<std::map<F, S,C>>& container)
{
  static_assert (std::is_trivial<F>::value
                 && std::is_trivial<S>::value,
                 "Cannot serialize map of this type");

  size_t N = container.size ();
  std::vector<size_t> tmp (N + 1);
  tmp[0] = (N);

  for (int ii = 1; ii < N + 1; ++ii)
    tmp[ii]= container[ii-1].size ();

  size_t ntotel = std::accumulate (tmp.begin () + 1,
                                   tmp.end (), 0);

  std::vector<unsigned char> res = write (tmp);
  res.reserve (ntotel * (sizeof (F) + sizeof (S)));

  for (int ii = 1; ii < N + 1; ++ii) {
    std::vector<unsigned char> tmp2 = write (container[ii-1]);
    res.insert (res.end (), tmp2.begin (), tmp2.end ());
  }

  return res;
}

//! Inverse of write for a vector of maps.
template <class F, class S>
void
read (const std::vector<unsigned char>& data,
      std::vector<std::map<F,S>> &container)
{
  static_assert (std::is_trivial<F>::value
                 && std::is_trivial<S>::value,
                 "Cannot serialize map of this type");

  size_t pair_size = (sizeof (F) + sizeof (S));
  const size_t *psize =
    (reinterpret_cast<const size_t*> (data.data ()));
  size_t num_maps = *psize;

  container.resize (num_maps);
  std::vector<size_t> size_vec (num_maps);

  size_t ii = 0;

  for (ii = 0, ++psize; ii < num_maps; ++ii, ++psize)
    size_vec[ii] = (*psize);

  auto dests = reinterpret_cast<const S*> (psize);

  for (size_t kk = 0; kk < num_maps; ++kk) {
    auto destf = reinterpret_cast<const F*> (dests);

    for (auto ii = 0; ii < size_vec[kk]; ++ii, ++destf)
      container[kk][*destf];

    dests = reinterpret_cast<const S*> (destf);

    for (auto ii = container[kk].begin ();
         ii != container[kk].end (); ++ii, ++dests)
      ii->second = *dests;
  }
}
}

#endif

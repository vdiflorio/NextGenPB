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

// Solver of ngpb_membrane: a lipid membrane (explicit or implicit), periodic
// lateral faces and a transmembrane applied potential, on top of the classic
// solver. Everything it adds lives here and in pb_membrane.cpp / pb_pbc.cpp;
// it reaches the shared code only through the virtual extension points at the
// end of poisson_boltzmann, whose neutral defaults keep ngpb unchanged.
struct pb_membrane : public poisson_boltzmann {
  using poisson_boltzmann::poisson_boltzmann;
};

#endif // PB_MEMBRANE_H

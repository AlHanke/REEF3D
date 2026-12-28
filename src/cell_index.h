/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2026 Hans Bihs

This file is part of REEF3D.

REEF3D is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------
Architect: Hans Bihs & Alexander Hanke
--------------------------------------------------------------------*/

#ifndef CELL_INDEX_H_
#define CELL_INDEX_H_

#include "lexer.h"

// index of cell (i,j) in the 2D arrays (wet, flagslice4)
inline long lij(const lexer *q, int ii, int jj) { return static_cast<long>(ii-q->imin)*q->jmax + (jj-q->jmin); }

// index of cell (i,j,k) in the 3D arrays (wet, flag4)
inline long cijk(const lexer *q, int ii, int jj, int kk) { return static_cast<long>(ii-q->imin)*q->jmax*q->kmax + (jj-q->jmin)*q->kmax + kk-q->kmin; }

// index of cell (i,j,k) in the 3D arrays7 (flag7)
inline long fijk(const lexer *q, int ii, int jj, int kk) { return static_cast<long>(ii-q->imin)*q->jmax*q->kmaxF + (jj-q->jmin)*q->kmaxF + kk-q->kmin; }

#endif

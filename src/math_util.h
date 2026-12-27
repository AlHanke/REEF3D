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
Architect: Alexander Hanke
--------------------------------------------------------------------*/

#ifndef MATH_UTIL_H_
#define MATH_UTIL_H_

#include<algorithm>
#include <cmath>

// floor(a/2^l) for negative a as well
inline int fsh(int a, int l) { return a>>l; }

// floor(a/r), also for negative a
inline int floor_div(int a, int r) { return (a>=0) ? a/r : -((-a+r-1)/r); }

inline double mmod(double a, double b)
{
    if(a*b<=0.0) return 0.0;

    return std::fabs(a)<std::fabs(b) ? a : b;
}

// monotonised central limiter of the two one-sided slopes
inline double mc(double dl, double dr)
{
    if(dl*dr<=0.0) return 0.0;

    return ((dl>0.0) ? 1.0 : -1.0) * std::min(std::min(2.0*fabs(dl), 2.0*fabs(dr)), 0.5*fabs(dl+dr));
}

// a wrapped to [0, period); a tiny negative a rounds to period when it is added, hence the last check
inline double wrap(double a, double period)
{
    double result = std::fmod(a, period);

    if(result<0.0)
    result += period;

    return (result>=period) ? 0.0 : result;
}

#endif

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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"boundarycheck.h"
#include"lexer.h"
#include"fdm.h"
#include"cell_index.h"

boundarycheck::boundarycheck()
{
}

boundarycheck::~boundarycheck()
{
}

int boundarycheck::boundcheck(lexer *p,  int ii, int jj, int kk, int margin)
{
    check=0;

    if(ii>=-margin && ii<p->knox+margin)
    if(jj>=-margin && jj<p->knoy+margin)
    if(kk>=-margin && kk<p->knoz+margin)
    check=1;

    if(check==1)
    if(p->flag4[cijk(p,ii-margin,jj,kk)]<0)
    if(p->flag4[cijk(p,ii+margin,jj,kk)]<0)
    if(p->flag4[cijk(p,ii,jj-margin,kk)]<0)
    if(p->flag4[cijk(p,ii,jj+margin,kk)]<0)
    if(p->flag4[cijk(p,ii,jj,kk-margin)]<0)
    if(p->flag4[cijk(p,ii,jj,kk+margin)]<0)
    if(p->flag4[cijk(p,ii,jj,kk)]<0)
    check=0;

    return check;
}

int boundarycheck::boundcheck_ik(lexer *p, int ii, int jj, int kk, int margin)
{
    check=0;

    if(ii>=-margin && ii<p->knox+margin)
    if(kk>=-margin && kk<p->knoz+margin)
    check=1;

    if(check==1)
    if(p->flag4[cijk(p,ii-margin,jj,kk)]<0)
    if(p->flag4[cijk(p,ii+margin,jj,kk)]<0)
    if(p->flag4[cijk(p,ii,jj,kk-margin)]<0)
    if(p->flag4[cijk(p,ii,jj,kk+margin)]<0)
    if(p->flag4[cijk(p,ii,jj,kk)]<0)
    check=0;

    return check;
}

int boundarycheck::ij_boundcheck(lexer *p, int ii, int jj, int margin)
{
    check=0;

    if(ii>=0 && ii<p->knox)
    if(jj>=0 && jj<p->knoy)
    check=1;

    if(check==1)
    {
    check=0;
	
    for(int kk=0; kk<p->knoz; ++kk)
    if(p->flag4[cijk(p,ii,jj,kk)]>0 || p->flag5[IJK]<0)
    check=1;
    }

    return check;
}

int boundarycheck::ij_boundcheck_topo(lexer *p, int ii, int jj, int margin)
{
    check=0;

    if(ii>=0 && ii<p->knox)
    if(jj>=0 && jj<p->knoy)
    check=1;

    if(check==1)
    {
    check=0;
	
    for(int kk=0; kk<p->knoz; ++kk)
    if(p->flag4[cijk(p,ii,jj,kk)]>SOLID_FLAG || p->flag5[IJK]<0)
    check=1;
    }

    return check;
}

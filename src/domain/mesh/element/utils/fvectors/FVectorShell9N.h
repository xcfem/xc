// -*-c++-*-
//----------------------------------------------------------------------------
//  XC program; finite element analysis code
//  for structural analysis and design.
//
//  Copyright (C)  Luis C. Pérez Tato
//
//  This program derives from OpenSees <http://opensees.berkeley.edu>
//  developed by the  «Pacific earthquake engineering research center».
//
//  Except for the restrictions that may arise from the copyright
//  of the original program (see copyright_opensees.txt)
//  XC is free software: you can redistribute it and/or modify
//  it under the terms of the GNU General Public License as published by
//  the Free Software Foundation, either version 3 of the License, or 
//  (at your option) any later version.
//
//  This software is distributed in the hope that it will be useful, but 
//  WITHOUT ANY WARRANTY; without even the implied warranty of
//  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//  GNU General Public License for more details. 
//
//
// You should have received a copy of the GNU General Public License 
// along with this program.
// If not, see <http://www.gnu.org/licenses/>.
//----------------------------------------------------------------------------
//FVectorShell9N.h

#ifndef FVectorShell9N_h
#define FVectorShell9N_h

#include "domain/mesh/element/utils/fvectors/FVectorData.h"

namespace XC {
class Vector;

//! @ingroup ElemFV
//
//! @brief Ingernal forces for a shell element.
class FVectorShell9N: public FVectorData<54>
  {
  public:
    FVectorShell9N(void);
    FVectorShell9N(const FVectorShell9N &);
    explicit FVectorShell9N(const Vector &);
    FVectorShell9N &operator=(const FVectorShell9N &);
    void zero(void);

    FVectorShell9N &operator*=(const double &d);
    FVectorShell9N &operator+=(const FVectorShell9N &);
    FVectorShell9N &operator-=(const FVectorShell9N &);

    void addForce(const size_t &inod,const double &,const double &,const double &);
    void addMoment(const size_t &inod,const double &,const double &,const double &);

    void Print(std::ostream &os) const;
  };

} // end of XC namespace

#endif



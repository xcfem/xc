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
//FVectorShell9N.cc

#include "FVectorShell9N.h"
#include <utility/matrix/Vector.h>

//! @brief Default constructor.
XC::FVectorShell9N::FVectorShell9N(void)
  : FVectorData<54>() { zero(); }

//! @brief Copy constructor.
XC::FVectorShell9N::FVectorShell9N(const FVectorShell9N &other)
  : FVectorData<54>(other)
  {
    p[0]= other.p[0]; p[1]= other.p[1]; p[2]= other.p[2];
    p[3]= other.p[3]; p[4]= other.p[4]; p[5]= other.p[5];
    p[6]= other.p[6]; p[7]= other.p[7]; p[8]= other.p[8];
    p[9]= other.p[9]; p[10]= other.p[10]; p[11]= other.p[11];
    p[12]= other.p[12]; p[13]= other.p[13]; p[14]= other.p[14];
    p[15]= other.p[15]; p[16]= other.p[16]; p[17]= other.p[17];
    p[18]= other.p[18]; p[19]= other.p[19]; p[20]= other.p[20];
    p[21]= other.p[21]; p[22]= other.p[22]; p[23]= other.p[23];
    p[24]= other.p[24]; p[25]= other.p[25]; p[26]= other.p[26];
    p[27]= other.p[27]; p[28]= other.p[28]; p[29]= other.p[29];
    p[30]= other.p[30]; p[31]= other.p[31]; p[32]= other.p[32];
    p[33]= other.p[33]; p[34]= other.p[34]; p[35]= other.p[35];
    p[36]= other.p[36]; p[37]= other.p[37]; p[38]= other.p[38];
    p[39]= other.p[39]; p[40]= other.p[40]; p[41]= other.p[41];
    p[42]= other.p[42]; p[43]= other.p[43]; p[44]= other.p[44];
    p[45]= other.p[45]; p[46]= other.p[46]; p[47]= other.p[47];
    p[48]= other.p[48]; p[49]= other.p[49]; p[50]= other.p[50];
    p[51]= other.p[51]; p[52]= other.p[52]; p[53]= other.p[53];
  }

//! @brief Constructor a partir de un vector.
XC::FVectorShell9N::FVectorShell9N(const Vector &v)
  {
    if(v.Size()>=54)
      {
        p[0]= v[0]; p[1]= v[1]; p[2]= v[2]; p[3]= v[3]; p[4]= v[4];
        p[5]= v[5]; p[6]= v[6]; p[7]= v[7]; p[8]= v[8]; p[9]= v[9];
        p[10]= v[10]; p[11]= v[11]; p[12]= v[12]; p[13]= v[13]; p[14]= v[14];
        p[15]= v[15]; p[16]= v[16]; p[17]= v[17]; p[18]= v[18]; p[19]= v[19];
        p[20]= v[20]; p[21]= v[21]; p[22]= v[22]; p[23]= v[23]; p[24]= v[24];
	p[25]= v[25]; p[26]= v[26]; p[27]= v[27]; p[28]= v[28]; p[29]= v[29];
	p[30]= v[30]; p[31]= v[31]; p[32]= v[32]; p[33]= v[33]; p[34]= v[34];
	p[35]= v[35]; p[36]= v[36]; p[37]= v[37]; p[38]= v[38]; p[39]= v[39];
	p[40]= v[40]; p[41]= v[41]; p[42]= v[42]; p[43]= v[43]; p[44]= v[44];
	p[45]= v[45]; p[46]= v[46]; p[47]= v[47]; p[48]= v[48]; p[49]= v[49];
	p[50]= v[50]; p[51]= v[51]; p[52]= v[52]; p[53]= v[53];
      }
    else
      std::cerr << getClassName() << "::" << __FUNCTION__
	        << "; a vector of dimension 54 was expected." << std::endl;
  }

//! @brief Assignment operator.
XC::FVectorShell9N &XC::FVectorShell9N::operator=(const XC::FVectorShell9N &other)
  {
    p[0]= other.p[0]; p[1]= other.p[1]; p[2]= other.p[2];
    p[3]= other.p[3]; p[4]= other.p[4]; p[5]= other.p[5];
    p[6]= other.p[6]; p[7]= other.p[7]; p[8]= other.p[8];
    p[9]= other.p[9]; p[10]= other.p[10]; p[11]= other.p[11];
    p[12]= other.p[12]; p[13]= other.p[13]; p[14]= other.p[14];
    p[15]= other.p[15]; p[16]= other.p[16]; p[17]= other.p[17];
    p[18]= other.p[18]; p[19]= other.p[19]; p[20]= other.p[20];
    p[21]= other.p[21]; p[22]= other.p[22]; p[23]= other.p[23];
    p[24]= other.p[24]; p[25]= other.p[25]; p[26]= other.p[26];
    p[27]= other.p[27]; p[28]= other.p[28]; p[29]= other.p[29];
    p[30]= other.p[30]; p[31]= other.p[31]; p[32]= other.p[32];
    p[33]= other.p[33]; p[34]= other.p[34]; p[35]= other.p[35];
    p[36]= other.p[36]; p[37]= other.p[37]; p[38]= other.p[38];
    p[39]= other.p[39]; p[40]= other.p[40]; p[41]= other.p[41];
    p[42]= other.p[42]; p[43]= other.p[43]; p[44]= other.p[44];
    p[45]= other.p[45]; p[46]= other.p[46]; p[47]= other.p[47];
    p[48]= other.p[48]; p[49]= other.p[49]; p[50]= other.p[50];
    p[51]= other.p[51]; p[52]= other.p[52]; p[53]= other.p[53];
    return *this;
  }

void XC::FVectorShell9N::zero(void)
  {
    p[0]= 0.0; p[1]= 0.0; p[2]= 0.0; p[3]= 0.0; p[4]= 0.0; p[5]= 0.0;
    p[6]= 0.0; p[7]= 0.0; p[8]= 0.0; p[9]= 0.0; p[10]= 0.0; p[11]= 0.0;
    p[12]= 0.0; p[13]= 0.0; p[14]= 0.0; p[15]= 0.0; p[16]= 0.0; p[17]= 0.0;
    p[18]= 0.0; p[19]= 0.0; p[20]= 0.0; p[21]= 0.0; p[22]= 0.0; p[23]= 0.0;
    p[24]= 0.0; p[25]= 0.0; p[26]= 0.0; p[27]= 0.0; p[28]= 0.0; p[29]= 0.0;
    p[30]= 0.0; p[31]= 0.0; p[32]= 0.0; p[33]= 0.0; p[34]= 0.0; p[35]= 0.0;
    p[36]= 0.0; p[37]= 0.0; p[38]= 0.0; p[39]= 0.0; p[40]= 0.0; p[41]= 0.0;
    p[42]= 0.0; p[43]= 0.0; p[44]= 0.0; p[45]= 0.0; p[46]= 0.0; p[47]= 0.0;
    p[48]= 0.0; p[49]= 0.0; p[50]= 0.0; p[51]= 0.0; p[52]= 0.0; p[53]= 0.0;
  }

XC::FVectorShell9N &XC::FVectorShell9N::operator*=(const double &d)
  {
    p[0]*= d; p[1]*= d; p[2]*= d; p[3]*= d; p[4]*= d; p[5]*= d;
    p[6]*= d; p[7]*= d; p[8]*= d; p[9]*= d; p[10]*= d; p[11]*= d;
    p[12]*= d; p[13]*= d; p[14]*= d; p[15]*= d; p[16]*= d; p[17]*= d;
    p[18]*= d; p[19]*= d; p[20]*= d; p[21]*= d; p[22]*= d; p[23]*= d;
    p[24]*= d; p[25]*= d; p[26]*= d; p[27]*= d; p[28]*= d; p[29]*= d;
    p[30]*= d; p[31]*= d; p[32]*= d; p[33]*= d; p[34]*= d; p[35]*= d;
    p[36]*= d; p[37]*= d; p[38]*= d; p[39]*= d; p[40]*= d; p[41]*= d;
    p[42]*= d; p[43]*= d; p[44]*= d; p[45]*= d; p[46]*= d; p[47]*= d;
    p[48]*= d; p[49]*= d; p[50]*= d; p[51]*= d; p[52]*= d; p[53]*= d;
    return *this;    
  }

XC::FVectorShell9N &XC::FVectorShell9N::operator+=(const FVectorShell9N &other)
  {
    p[0]+= other.p[0]; p[1]+= other.p[1]; p[2]+= other.p[2];
    p[3]+= other.p[3]; p[4]+= other.p[4]; p[5]+= other.p[5];
    p[6]+= other.p[6]; p[7]+= other.p[7]; p[8]+= other.p[8];
    p[9]+= other.p[9]; p[10]+= other.p[10]; p[11]+= other.p[11];
    p[12]+= other.p[12]; p[13]+= other.p[13]; p[14]+= other.p[14];
    p[15]+= other.p[15]; p[16]+= other.p[16]; p[17]+= other.p[17];
    p[18]+= other.p[18]; p[19]+= other.p[19]; p[20]+= other.p[20];
    p[21]+= other.p[21]; p[22]+= other.p[22]; p[23]+= other.p[23];
    p[24]+= other.p[24]; p[25]+= other.p[25]; p[26]+= other.p[26];
    p[27]+= other.p[27]; p[28]+= other.p[28]; p[29]+= other.p[29];
    p[30]+= other.p[30]; p[31]+= other.p[31]; p[32]+= other.p[32];
    p[33]+= other.p[33]; p[34]+= other.p[34]; p[35]+= other.p[35];
    p[36]+= other.p[36]; p[37]+= other.p[37]; p[38]+= other.p[38];
    p[39]+= other.p[39]; p[40]+= other.p[40]; p[41]+= other.p[41];
    p[42]+= other.p[42]; p[43]+= other.p[43]; p[44]+= other.p[44];
    p[45]+= other.p[45]; p[46]+= other.p[46]; p[47]+= other.p[47];
    p[48]+= other.p[48]; p[49]+= other.p[49]; p[50]+= other.p[50];
    p[51]+= other.p[51]; p[52]+= other.p[52]; p[53]+= other.p[53];
    return *this;    
  }

XC::FVectorShell9N &XC::FVectorShell9N::operator-=(const FVectorShell9N &other)
  {
    p[0]-= other.p[0]; p[1]-= other.p[1]; p[2]-= other.p[2];
    p[3]-= other.p[3]; p[4]-= other.p[4]; p[5]-= other.p[5];
    p[6]-= other.p[6]; p[7]-= other.p[7]; p[8]-= other.p[8];
    p[9]-= other.p[9]; p[10]-= other.p[10]; p[11]-= other.p[11];
    p[12]-= other.p[12]; p[13]-= other.p[13]; p[14]-= other.p[14];
    p[15]-= other.p[15]; p[16]-= other.p[16]; p[17]-= other.p[17];
    p[18]-= other.p[18]; p[19]-= other.p[19]; p[20]-= other.p[20];
    p[21]-= other.p[21]; p[22]-= other.p[22]; p[23]-= other.p[23];
    p[24]-= other.p[24]; p[25]-= other.p[25]; p[26]-= other.p[26];
    p[27]-= other.p[27]; p[28]-= other.p[28]; p[29]-= other.p[29];
    p[30]-= other.p[30]; p[31]-= other.p[31]; p[32]-= other.p[32];
    p[33]-= other.p[33]; p[34]-= other.p[34]; p[35]-= other.p[35];
    p[36]-= other.p[36]; p[37]-= other.p[37]; p[38]-= other.p[38];
    p[39]-= other.p[39]; p[40]-= other.p[40]; p[41]-= other.p[41];
    p[42]-= other.p[42]; p[43]-= other.p[43]; p[44]-= other.p[44];
    p[45]-= other.p[45]; p[46]-= other.p[46]; p[47]-= other.p[47];
    p[48]-= other.p[48]; p[49]-= other.p[49]; p[50]-= other.p[50];
    p[51]-= other.p[51]; p[52]-= other.p[52]; p[53]-= other.p[53];
    return *this;    
  }

//! @brief Adds the force being passed as parameter.
void XC::FVectorShell9N::addForce(const size_t &inod,const double &P1,const double &P2,const double &P3)
  {
    if(inod>8)
      std::cerr << "FVectorShell9N::addForce; node: "
                << inod << "out of range (0..3)." << std::endl;
    const size_t i= inod*6;
    p[i]-= P1;  //Node 1: i=0. Node 2: i=6. Node 3: i= 12. Node 4: i= 18
    p[i+1]-= P2;
    p[i+2]-= P3;
  }

//! @brief Adds the bending moment being passed as parameter.
void XC::FVectorShell9N::addMoment(const size_t &inod,const double &M1,const double &M2,const double &M3)
  {
    if(inod>8)
      std::cerr << "FVectorShell9N::addMoment; node: "
                << inod << "out of range (0..3)." << std::endl;
    const size_t i= inod*6+3;
    p[i]-= M1;  //Node 1: i=3. Node 2: i=9. Node 3: i= 15. Node 4: i= 21
    p[i+1]-= M2;
    p[i+2]-= M3;
  }

void XC::FVectorShell9N::Print(std::ostream &os) const
  {
    os << '['
       << p[0] << ',' << p[1] << ',' << p[2] << ',' << p[3] << ','
       << p[4] << ',' << p[5] << ',' << p[6] << ',' << p[7] << ','
       << p[8] << ',' << p[9] << ',' << p[10] << ',' << p[11] << ','
       << p[12] << ',' << p[13] << ',' << p[14] << ',' << p[15] << ','
       << p[16] << ',' << p[17] << ',' << p[18] << ',' << p[19] << ','
       << p[20] << ',' << p[21] << ',' << p[22] << ',' << p[23] << ','
       << p[24] << ',' << p[25] << ',' << p[26] << ',' << p[27] << ','
       << p[28] << ',' << p[29] << ',' << p[30] << ',' << p[31] << ','
       << p[32] << ',' << p[33] << ',' << p[34] << ',' << p[35] << ','
       << p[36] << ',' << p[37] << ',' << p[38] << ',' << p[39] << ','
       << p[40] << ',' << p[41] << ',' << p[42] << ',' << p[43] << ','
       << p[44] << ',' << p[45] << ',' << p[46] << ',' << p[47] << ','
       << p[48] << ',' << p[49] << ',' << p[50] << ',' << p[51] << ','
       << p[52] << ',' << p[53]
       << ']';
  }


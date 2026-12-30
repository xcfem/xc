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
//ShellCrdTransf3dBase.cc

#include "ShellCrdTransf3dBase.h"
#include "utility/matrix/Matrix.h"
#include <domain/mesh/node/Node.h>

#include "utility/actor/objectBroker/FEM_ObjectBroker.h"
#include "utility/actor/actor/MovableVector.h"
#include "utility/matrix/ID.h"
#include "domain/mesh/element/utils/coordTransformation/R3vectors.h"
#include "domain/mesh/element/utils/NodePtrs.h"
#include "domain/mesh/element/plane/shell/Shell4NBase.h"


#include "utility/geom/pos_vec/Pos2d.h"
#include "utility/geom/pos_vec/Pos3d.h"
#include "utility/geom/pos_vec/Vector3d.h"
#include "utility/geom/pos_vec/Vector2d.h"
#include "utility/geom/d2/Plane.h"
#include "utility/geom/coo_sys/ref_sys/Ref2d3d.h"

//! @brief Default constructor
XC::ShellCrdTransf3dBase::ShellCrdTransf3dBase(void)
  : CommandEntity(), MovableObject(0), theNodes(nullptr),
    vpos_centroide(3,0.0), g1(3,0.0), g2(3,0.0), g3(3,0.0) {}

//! @brief Default constructor
XC::ShellCrdTransf3dBase::ShellCrdTransf3dBase(const Vector &v1,const Vector &v2,const Vector &v3)
  : CommandEntity(), MovableObject(0), theNodes(nullptr),
    vpos_centroide(3,0.0), g1(v1), g2(v2), g3(v3) {}

//! @brief Assigns the unit vectors of the transformation.
void XC::ShellCrdTransf3dBase::setUnitVectors(const Vector &v1, const Vector &v2, const Vector &v3)
  {
    g1= v1;
    g2= v2;
    g3= v3;
  }

//! @brief Assigns the unit vectors of the transformation.
void XC::ShellCrdTransf3dBase::setUnitVectors(const Vector3d &v1, const Vector3d &v2, const Vector3d &v3)
  {
    g1= Vector(v1);
    g2= Vector(v2);
    g3= Vector(v3);
  }

//! @brief Assigns the unit vectors of the transformation.
void XC::ShellCrdTransf3dBase::setUnitVectors(const Vector &v1, const Vector &v2)
  {
    g1= v1;
    g2= v2;
    const Vector3d v3d1(v1[0], v1[1], v1[2]);
    const Vector3d v3d2(v2[0], v2[1], v2[2]);
    const Vector3d v3d3(v3d1.getCross(v3d2));
    g3= Vector(v3d3);
  }

//! @brief Assigns the unit vectors of the transformation.
void XC::ShellCrdTransf3dBase::setUnitVectors(const Vector3d &v1, const Vector3d &v2)
  {
    g1= Vector(v1);
    g2= Vector(v2);
    g3= Vector(v1.getCross(v2));
  }

int XC::ShellCrdTransf3dBase::initialize(const NodePtrs &ptrs)
  {
    theNodes= &ptrs;
    theNodes->checkDimension(3);
    vpos_centroide.Zero();
    vpos_centroide+= ptrs[0]->getCrds();
    vpos_centroide+= ptrs[1]->getCrds();
    vpos_centroide+= ptrs[2]->getCrds();
    vpos_centroide+= ptrs[3]->getCrds();
    vpos_centroide/=4.0;
    return 0;
  }

//! @brief Update local coordinates of the nodes.
int XC::ShellCrdTransf3dBase::setup_nodal_local_coordinates(void) const
  {
    const Shell4NBase *element= dynamic_cast<const Shell4NBase *>(Owner());
    Shell4NBase::pointer_to_xl xl= element->get_xl();
    //local nodal coordinates in plane of shell
    for(int i= 0;i<4;i++)
      {
        const Vector &coorI= (*theNodes)[i]->getCrds();
        xl[0][i]= coorI^g1;
        xl[1][i]= coorI^g2;
      }
    return 0;
  }

//! @brief Returns element's plane.
Plane XC::ShellCrdTransf3dBase::getPlane(void) const
  {
    const Vector &vO= getVPosCentroide();
    const Pos3d O(vO[0],vO[1],vO[2]);
    const Vector3d v= Vector3d(g3[0],g3[1],g3[2]);
    return Plane(O,v);
  }

//! @brief Returns point's projection over element's plane.
Pos3d XC::ShellCrdTransf3dBase::getProj(const Pos3d &p)
  { return getPlane().Projection(p); }

//! @brief Returns a matrix with the axes of the element as matrix rows
//! [[x1,y1,z1],[x2,y2,z2],...·]
XC::Matrix XC::ShellCrdTransf3dBase::getLocalAxes(bool initialGeometry) const
  {
    if(!initialGeometry)
      std::cerr << getClassName() << "::" << __FUNCTION__
	        << "; for deformed geometry not implemented."
                << std::endl;
    return getTrfMatrix();
  }

//! @brief Returns element's reference.
Ref2d3d XC::ShellCrdTransf3dBase::getLocalReference(bool initialGeometry) const
  {
    if(!initialGeometry)
      std::cerr << getClassName() << "::" << __FUNCTION__
		<< ";  for deformed geometry not implemented."
                << std::endl;
    const Vector &vO= getVPosCentroide();
    const Pos3d O(vO[0],vO[1],vO[2]);
    const Vector3d v1= Vector3d(g1[0],g1[1],g1[2]);
    const Vector3d v2= Vector3d(g2[0],g2[1],g2[2]);
    return Ref2d3d(O,v1,v2);
  }

//! @brief Returns point's local coordinates.
Pos2d XC::ShellCrdTransf3dBase::getLocalCoordinates(const Pos3d &p) const
  {
    //local coordinates of point in plane of shell
    const Vector coorI(p.x(),p.y(),p.z());
    return Pos2d(coorI^g1,coorI^g2);
  }

//! @brief Return natural coordinates for point xyz (in cartesian coord.)
//! based on \$ 23.6 from Felippa book:"Introduction to Finite Element Methods"
//! see IFEM.Ch23.pdf
//!
//! @param p: position in global coordinates.
//! @param xl: local coordinates of the nodes
XC::ParticlePos3d XC::ShellCrdTransf3dBase::getNaturalCoordinates(const Pos3d &pg,double xl[2][4]) const
  {
    ParticlePos3d retval;
    const double &x1= xl[0][0]; const double &x2= xl[0][1]; const double &x3= xl[0][2]; const double &x4= xl[0][3];
    const double &y1= xl[1][0]; const double &y2= xl[1][1]; const double &y3= xl[1][2]; const double &y4= xl[1][3];
    const double xb= x1-x2+x3-x4;
    const double yb= y1-y2+y3-y4;
    const double xcChi= x1+x2-x3-x4;
    const double ycChi= y1+y2-y3-y4;
    const double xcEta= x1-x2-x3+x4;
    const double ycEta= y1-y2-y3+y4;
    const double x0= (x1+x2+x3+x4)/4.0;
    const double y0= (y1+y2+y3+y4)/4.0;
    const double J0= (x3-x1)*(y4-y2)-(x4-x2)*(y3-y1); 
    const double A=J0/2.0;
    const double J1= (x3-x4)*(y1-y2)-(x1-x2)*(y3-y4);
    const double J2= (x2-x3)*(y1-y4)-(x1-x4)*(y2-y3);
    const Pos2d p= getLocalCoordinates(pg);
    const double dx= p.x()-x0;
    const double dy= p.y()-y0;
    const double bChi= A-dx*yb+dy*xb;
    const double bEta= -A-dx*yb+dy*xb;
    const double cChi= dx*ycChi-dy*xcChi;
    const double cEta= dx*ycEta-dy*xcEta;
    retval.set_r_coordinate(2*cChi/(-sqrt(bChi*bChi-2*J1*cChi)-bChi ));
    retval.set_s_coordinate(2*cEta/( sqrt(bEta*bEta+2*J2*cEta)-bEta));
    return retval;
  }


//! @brief Return the transformation matrix.
XC::Matrix XC::ShellCrdTransf3dBase::getTrfMatrix(void) const
  {
    Matrix R(3,3);
    // Fill in transformation matrix
    R(0,0)= g1(0); R(0,1)= g1(1); R(0,2)= g1(2);
    R(1,0)= g2(0); R(1,1)= g2(1); R(1,2)= g2(2);
    R(2,0)= g3(0); R(2,1)= g3(1); R(2,2)= g3(2);
    return R;
  }

//! @brief Returns the vector in global coordinates (four node version).
XC::Vector XC::ShellCrdTransf3dBase::local_to_global_4n(const Vector &pl) const
  {
    Vector retval(24);
    const Matrix &R= getTrfMatrix();
    //Node 1.
    retval(0)= R(0,0)*pl[0] + R(1,0)*pl[1] + R(2,0)*pl[2];
    retval(1)= R(0,1)*pl[0] + R(1,1)*pl[1] + R(2,1)*pl[2];
    retval(2)= R(0,2)*pl[0] + R(1,2)*pl[1] + R(2,2)*pl[2];

    retval(3)= R(0,0)*pl[3] + R(1,0)*pl[4] + R(2,0)*pl[5];
    retval(4)= R(0,1)*pl[3] + R(1,1)*pl[4] + R(2,1)*pl[5];
    retval(5)= R(0,2)*pl[3] + R(1,2)*pl[4] + R(2,2)*pl[5];

    //Node 2.
    retval(6)= R(0,0)*pl[6] + R(1,0)*pl[7] + R(2,0)*pl[8];
    retval(7)= R(0,1)*pl[6] + R(1,1)*pl[7] + R(2,1)*pl[8];
    retval(8)= R(0,2)*pl[6] + R(1,2)*pl[7] + R(2,2)*pl[8];

    retval(9)= R(0,0)*pl[9] + R(1,0)*pl[10] + R(2,0)*pl[11];
    retval(10)= R(0,1)*pl[9] + R(1,1)*pl[10] + R(2,1)*pl[11];
    retval(11)= R(0,2)*pl[9] + R(1,2)*pl[10] + R(2,2)*pl[11];

    //Node 3.
    retval(12)= R(0,0)*pl[12] + R(1,0)*pl[13] + R(2,0)*pl[14];
    retval(13)= R(0,1)*pl[12] + R(1,1)*pl[13] + R(2,1)*pl[14];
    retval(14)= R(0,2)*pl[12] + R(1,2)*pl[13] + R(2,2)*pl[14];

    retval(15)= R(0,0)*pl[15] + R(1,0)*pl[16] + R(2,0)*pl[17];
    retval(16)= R(0,1)*pl[15] + R(1,1)*pl[16] + R(2,1)*pl[17];
    retval(17)= R(0,2)*pl[15] + R(1,2)*pl[16] + R(2,2)*pl[17];

    //Node 4.
    retval(18)= R(0,0)*pl[18] + R(1,0)*pl[19] + R(2,0)*pl[20];
    retval(19)= R(0,1)*pl[18] + R(1,1)*pl[19] + R(2,1)*pl[20];
    retval(20)= R(0,2)*pl[18] + R(1,2)*pl[19] + R(2,2)*pl[20];

    retval(21)= R(0,0)*pl[21] + R(1,0)*pl[22] + R(2,0)*pl[23];
    retval(22)= R(0,1)*pl[21] + R(1,1)*pl[22] + R(2,1)*pl[23];
    retval(23)= R(0,2)*pl[21] + R(1,2)*pl[22] + R(2,2)*pl[23];

    return retval;
  }

//! @brief Returns the vector in global coordinates (nine node version).
XC::Vector XC::ShellCrdTransf3dBase::local_to_global_9n(const Vector &pl) const
  {
    Vector retval(54);
    const Matrix &R= getTrfMatrix();
    //Node 1.
    retval(0)= R(0,0)*pl[0] + R(1,0)*pl[1] + R(2,0)*pl[2];
    retval(1)= R(0,1)*pl[0] + R(1,1)*pl[1] + R(2,1)*pl[2];
    retval(2)= R(0,2)*pl[0] + R(1,2)*pl[1] + R(2,2)*pl[2];

    retval(3)= R(0,0)*pl[3] + R(1,0)*pl[4] + R(2,0)*pl[5];
    retval(4)= R(0,1)*pl[3] + R(1,1)*pl[4] + R(2,1)*pl[5];
    retval(5)= R(0,2)*pl[3] + R(1,2)*pl[4] + R(2,2)*pl[5];

    //Node 2.
    retval(6)= R(0,0)*pl[6] + R(1,0)*pl[7] + R(2,0)*pl[8];
    retval(7)= R(0,1)*pl[6] + R(1,1)*pl[7] + R(2,1)*pl[8];
    retval(8)= R(0,2)*pl[6] + R(1,2)*pl[7] + R(2,2)*pl[8];

    retval(9)= R(0,0)*pl[9] + R(1,0)*pl[10] + R(2,0)*pl[11];
    retval(10)= R(0,1)*pl[9] + R(1,1)*pl[10] + R(2,1)*pl[11];
    retval(11)= R(0,2)*pl[9] + R(1,2)*pl[10] + R(2,2)*pl[11];

    //Node 3.
    retval(12)= R(0,0)*pl[12] + R(1,0)*pl[13] + R(2,0)*pl[14];
    retval(13)= R(0,1)*pl[12] + R(1,1)*pl[13] + R(2,1)*pl[14];
    retval(14)= R(0,2)*pl[12] + R(1,2)*pl[13] + R(2,2)*pl[14];

    retval(15)= R(0,0)*pl[15] + R(1,0)*pl[16] + R(2,0)*pl[17];
    retval(16)= R(0,1)*pl[15] + R(1,1)*pl[16] + R(2,1)*pl[17];
    retval(17)= R(0,2)*pl[15] + R(1,2)*pl[16] + R(2,2)*pl[17];

    //Node 4.
    retval(18)= R(0,0)*pl[18] + R(1,0)*pl[19] + R(2,0)*pl[20];
    retval(19)= R(0,1)*pl[18] + R(1,1)*pl[19] + R(2,1)*pl[20];
    retval(20)= R(0,2)*pl[18] + R(1,2)*pl[19] + R(2,2)*pl[20];

    retval(21)= R(0,0)*pl[21] + R(1,0)*pl[22] + R(2,0)*pl[23];
    retval(22)= R(0,1)*pl[21] + R(1,1)*pl[22] + R(2,1)*pl[23];
    retval(23)= R(0,2)*pl[21] + R(1,2)*pl[22] + R(2,2)*pl[23];
    
    //Node 5.
    retval(24)= R(0,0)*pl[24] + R(1,0)*pl[25] + R(2,0)*pl[26];
    retval(25)= R(0,1)*pl[24] + R(1,1)*pl[25] + R(2,1)*pl[26];
    retval(26)= R(0,2)*pl[24] + R(1,2)*pl[25] + R(2,2)*pl[26];

    retval(27)= R(0,0)*pl[27] + R(1,0)*pl[28] + R(2,0)*pl[29];
    retval(28)= R(0,1)*pl[27] + R(1,1)*pl[28] + R(2,1)*pl[29];
    retval(29)= R(0,2)*pl[27] + R(1,2)*pl[28] + R(2,2)*pl[29];
    
    //Node 6.
    retval(30)= R(0,0)*pl[30] + R(1,0)*pl[31] + R(2,0)*pl[32];
    retval(31)= R(0,1)*pl[30] + R(1,1)*pl[31] + R(2,1)*pl[32];
    retval(32)= R(0,2)*pl[30] + R(1,2)*pl[31] + R(2,2)*pl[32];

    retval(33)= R(0,0)*pl[33] + R(1,0)*pl[34] + R(2,0)*pl[35];
    retval(34)= R(0,1)*pl[33] + R(1,1)*pl[34] + R(2,1)*pl[35];
    retval(35)= R(0,2)*pl[33] + R(1,2)*pl[34] + R(2,2)*pl[35];
    
    //Node 7.
    retval(36)= R(0,0)*pl[36] + R(1,0)*pl[37] + R(2,0)*pl[38];
    retval(37)= R(0,1)*pl[36] + R(1,1)*pl[37] + R(2,1)*pl[38];
    retval(38)= R(0,2)*pl[36] + R(1,2)*pl[37] + R(2,2)*pl[38];

    retval(39)= R(0,0)*pl[39] + R(1,0)*pl[40] + R(2,0)*pl[41];
    retval(40)= R(0,1)*pl[39] + R(1,1)*pl[40] + R(2,1)*pl[41];
    retval(41)= R(0,2)*pl[39] + R(1,2)*pl[40] + R(2,2)*pl[41];
    
    //Node 8.
    retval(42)= R(0,0)*pl[42] + R(1,0)*pl[43] + R(2,0)*pl[44];
    retval(43)= R(0,1)*pl[42] + R(1,1)*pl[43] + R(2,1)*pl[44];
    retval(44)= R(0,2)*pl[42] + R(1,2)*pl[43] + R(2,2)*pl[44];

    retval(45)= R(0,0)*pl[45] + R(1,0)*pl[46] + R(2,0)*pl[47];
    retval(46)= R(0,1)*pl[45] + R(1,1)*pl[46] + R(2,1)*pl[47];
    retval(47)= R(0,2)*pl[45] + R(1,2)*pl[46] + R(2,2)*pl[47];
    
    //Node 9.
    retval(48)= R(0,0)*pl[48] + R(1,0)*pl[49] + R(2,0)*pl[50];
    retval(49)= R(0,1)*pl[48] + R(1,1)*pl[49] + R(2,1)*pl[50];
    retval(50)= R(0,2)*pl[48] + R(1,2)*pl[49] + R(2,2)*pl[50];

    retval(51)= R(0,0)*pl[51] + R(1,0)*pl[52] + R(2,0)*pl[53];
    retval(52)= R(0,1)*pl[51] + R(1,1)*pl[52] + R(2,1)*pl[53];
    retval(53)= R(0,2)*pl[51] + R(1,2)*pl[52] + R(2,2)*pl[53];

    return retval;
  }

//! @brief Returns the matrix in global coordinates (four node version).
XC::Matrix XC::ShellCrdTransf3dBase::local_to_global_4n(const Matrix &kl) const
  {
    static Matrix tmp(24,24);
    const Matrix &R= getTrfMatrix();

    // Transform local matrix to global system
    // First compute kl*T_{lg}
    for(int m = 0; m < 24; m++)
      {
        tmp(m,0)= kl(m,0)*R(0,0) + kl(m,1)*R(1,0)  + kl(m,2)*R(2,0);
        tmp(m,1)= kl(m,0)*R(0,1) + kl(m,1)*R(1,1)  + kl(m,2)*R(2,1);
        tmp(m,2)= kl(m,0)*R(0,2) + kl(m,1)*R(1,2)  + kl(m,2)*R(2,2);

        tmp(m,3)= kl(m,3)*R(0,0) + kl(m,4)*R(1,0)  + kl(m,5)*R(2,0);
        tmp(m,4)= kl(m,3)*R(0,1) + kl(m,4)*R(1,1)  + kl(m,5)*R(2,1);
        tmp(m,5)= kl(m,3)*R(0,2) + kl(m,4)*R(1,2)  + kl(m,5)*R(2,2);

        tmp(m,6)= kl(m,6)*R(0,0) + kl(m,7)*R(1,0)  + kl(m,8)*R(2,0);
        tmp(m,7)= kl(m,6)*R(0,1) + kl(m,7)*R(1,1)  + kl(m,8)*R(2,1);
        tmp(m,8)= kl(m,6)*R(0,2) + kl(m,7)*R(1,2)  + kl(m,8)*R(2,2);

        tmp(m,9)= kl(m,9)*R(0,0) + kl(m,10)*R(1,0) + kl(m,11)*R(2,0);
        tmp(m,10)= kl(m,9)*R(0,1) + kl(m,10)*R(1,1) + kl(m,11)*R(2,1);
        tmp(m,11)= kl(m,9)*R(0,2) + kl(m,10)*R(1,2) + kl(m,11)*R(2,2);

        tmp(m,12)= kl(m,12)*R(0,0) + kl(m,13)*R(1,0) + kl(m,14)*R(2,0);
        tmp(m,13)= kl(m,12)*R(0,1) + kl(m,13)*R(1,1) + kl(m,14)*R(2,1);
        tmp(m,14)= kl(m,12)*R(0,2) + kl(m,13)*R(1,2) + kl(m,14)*R(2,2);

        tmp(m,15)= kl(m,15)*R(0,0) + kl(m,16)*R(1,0) + kl(m,17)*R(2,0);
        tmp(m,16)= kl(m,15)*R(0,1) + kl(m,16)*R(1,1) + kl(m,17)*R(2,1);
        tmp(m,17)= kl(m,15)*R(0,2) + kl(m,16)*R(1,2) + kl(m,17)*R(2,2);

        tmp(m,18)= kl(m,18)*R(0,0) + kl(m,19)*R(1,0) + kl(m,20)*R(2,0);
        tmp(m,19)= kl(m,18)*R(0,1) + kl(m,19)*R(1,1) + kl(m,20)*R(2,1);
        tmp(m,20)= kl(m,18)*R(0,2) + kl(m,19)*R(1,2) + kl(m,20)*R(2,2);

        tmp(m,21)= kl(m,21)*R(0,0) + kl(m,22)*R(1,0) + kl(m,23)*R(2,0);
        tmp(m,22)= kl(m,21)*R(0,1) + kl(m,22)*R(1,1) + kl(m,23)*R(2,1);
        tmp(m,23)= kl(m,21)*R(0,2) + kl(m,22)*R(1,2) + kl(m,23)*R(2,2);
      }

    Matrix retval(24,24); // Global matrix for return
    // Now compute T'_{lg}*(kl*T_{lg})
    for(int m = 0;m<24;m++)
      {
        retval(0,m) = R(0,0)*tmp(0,m) + R(1,0)*tmp(1,m)  + R(2,0)*tmp(2,m);
        retval(1,m) = R(0,1)*tmp(0,m) + R(1,1)*tmp(1,m)  + R(2,1)*tmp(2,m);
        retval(2,m) = R(0,2)*tmp(0,m) + R(1,2)*tmp(1,m)  + R(2,2)*tmp(2,m);

        retval(3,m) = R(0,0)*tmp(3,m) + R(1,0)*tmp(4,m)  + R(2,0)*tmp(5,m);
        retval(4,m) = R(0,1)*tmp(3,m) + R(1,1)*tmp(4,m)  + R(2,1)*tmp(5,m);
        retval(5,m) = R(0,2)*tmp(3,m) + R(1,2)*tmp(4,m)  + R(2,2)*tmp(5,m);

        retval(6,m) = R(0,0)*tmp(6,m) + R(1,0)*tmp(7,m)  + R(2,0)*tmp(8,m);
        retval(7,m) = R(0,1)*tmp(6,m) + R(1,1)*tmp(7,m)  + R(2,1)*tmp(8,m);
        retval(8,m) = R(0,2)*tmp(6,m) + R(1,2)*tmp(7,m)  + R(2,2)*tmp(8,m);

        retval(9,m)  = R(0,0)*tmp(9,m) + R(1,0)*tmp(10,m) + R(2,0)*tmp(11,m);
        retval(10,m) = R(0,1)*tmp(9,m) + R(1,1)*tmp(10,m) + R(2,1)*tmp(11,m);
        retval(11,m) = R(0,2)*tmp(9,m) + R(1,2)*tmp(10,m) + R(2,2)*tmp(11,m);

        retval(12,m) = R(0,0)*tmp(12,m) + R(1,0)*tmp(13,m) + R(2,0)*tmp(14,m);
        retval(13,m) = R(0,1)*tmp(12,m) + R(1,1)*tmp(13,m) + R(2,1)*tmp(14,m);
        retval(14,m) = R(0,2)*tmp(12,m) + R(1,2)*tmp(13,m) + R(2,2)*tmp(14,m);

        retval(15,m) = R(0,0)*tmp(15,m) + R(1,0)*tmp(16,m) + R(2,0)*tmp(17,m);
        retval(16,m) = R(0,1)*tmp(15,m) + R(1,1)*tmp(16,m) + R(2,1)*tmp(17,m);
        retval(17,m) = R(0,2)*tmp(15,m) + R(1,2)*tmp(16,m) + R(2,2)*tmp(17,m);

        retval(18,m) = R(0,0)*tmp(18,m) + R(1,0)*tmp(19,m) + R(2,0)*tmp(20,m);
        retval(19,m) = R(0,1)*tmp(18,m) + R(1,1)*tmp(19,m) + R(2,1)*tmp(20,m);
        retval(20,m) = R(0,2)*tmp(18,m) + R(1,2)*tmp(19,m) + R(2,2)*tmp(20,m);

        retval(21,m) = R(0,0)*tmp(21,m) + R(1,0)*tmp(22,m) + R(2,0)*tmp(23,m);
        retval(22,m) = R(0,1)*tmp(21,m) + R(1,1)*tmp(22,m) + R(2,1)*tmp(23,m);
        retval(23,m) = R(0,2)*tmp(21,m) + R(1,2)*tmp(22,m) + R(2,2)*tmp(23,m);
      }
    return retval;
  }


//! @brief Returns the matrix in global coordinates (nine node version).
XC::Matrix XC::ShellCrdTransf3dBase::local_to_global_9n(const Matrix &kl) const
  {
    static Matrix tmp(54,54);
    const Matrix &R= getTrfMatrix();

    // Transform local matrix to global system
    // First compute kl*T_{lg}
    for(int m = 0; m < 54; m++)
      {
        for (int n = 0; n < 54; n++)
	  {
	    const int b = 3 * (n / 3);  // first column of the block: 0, 3, 6, ..., 21
	    const int j = n % 3;        // column of R: 0, 1, 2

	    tmp(m,n) = kl(m,b)*R(0,j) + kl(m,b+1)*R(1,j) + kl(m,b+2)*R(2,j);
	  }
      }

    Matrix retval(54,54); // Global matrix for return
    // Now compute T'_{lg}*(kl*T_{lg})
    for(int m = 0;m<54;m++)
      {
	for (int n = 0; n < 54; n++)
	  {
	    const int b = 3 * (n / 3);  // first row of the block: 0, 3, 6, ..., 21
	    const int j = n % 3;        // column of R: 0, 1, 2

	    retval(n,m) = R(0,j)*tmp(b,m) + R(1,j)*tmp(b+1,m) + R(2,j)*tmp(b+2,m);
	  }
      }
    return retval;
  }

//! @brief Returns the load vector in global coordinates.
const XC::Vector &XC::ShellCrdTransf3dBase::local_to_global_resisting_force(const Vector &pl) const
  {
    // transform resisting forces  from local to global coordinates
    static Vector pg_24(24);
    static Vector pg_54(54);
    const int sz= pl.Size();
    if(sz==24)
      {
	pg_24= local_to_global_4n(pl);
	return pg_24;
      }
    else if(sz==54)
      {
	pg_54= local_to_global_9n(pl);
	return pg_54;
      }
    else
      {
	std::cerr << getClassName() << "::" << __FUNCTION__
		  << "; unexpected size of the load vector: "
		  << sz
	          << " expected sizes were 24 (four nodes) or 54 (nine nodes)."
		  << std::endl;
	exit(-1);
	return pg_54;
      }
  }

//! @brief Returns the stiffness matrix in global coordinates.
const XC::Matrix &XC::ShellCrdTransf3dBase::local_to_global_stiff_matrix(const Matrix &kl) const
  {
    static Matrix kg_24(24,24);
    static Matrix kg_54(54,54);
    const int sz= kl.noRows();
    if(sz==24)
      {
	kg_24= local_to_global_4n(kl);
	return kg_24;
      }
    else if(sz==54)
      {
	kg_54= local_to_global_9n(kl);
	return kg_54;
      }
    else
      {
	std::cerr << getClassName() << "::" << __FUNCTION__
		  << "; unexpected size of the load vector: "
		  << sz
	          << " expected sizes were 24 (four nodes) or 54 (nine nodes)."
		  << std::endl;
	exit(-1);
	return kg_54;
      }
  }

//! @brief Return the tangent stiffness matrix expressed in
//! the global coordinate sistem.
void XC::ShellCrdTransf3dBase::getGlobalTangent(Matrix &stiff) const
  { //Already in global coordinates by default.
  }

//! @brief Returns the load vector expressend in global coordinates.
const XC::Vector &XC::ShellCrdTransf3dBase::getGlobalResistingForce(const Vector &p0) const
  { return local_to_global_resisting_force(p0); }

//! @brief Returns the residual vector and tangent stiffness matrix expressed in
//! the global coordinate sistem.
void XC::ShellCrdTransf3dBase::getGlobalResidAndTangent(Vector &resid,Matrix &stiff) const
  { //Already in global coordinates by default.
  }

//! @brief Returns the vector expressed in global coordinates.
const XC::Vector &XC::ShellCrdTransf3dBase::getVectorGlobalCoordFromLocal(const Vector &localCoords) const
  {
    const Matrix &R= getTrfMatrix();
    static Vector retval(3);
    // retval = Rlj'*localCoords (Multiplica el vector por R traspuesta).
    retval(0)= R(0,0)*localCoords(0) + R(1,0)*localCoords(1) + R(2,0)*localCoords(2);
    retval(1)= R(0,1)*localCoords(0) + R(1,1)*localCoords(1) + R(2,1)*localCoords(2);
    retval(2)= R(0,2)*localCoords(0) + R(1,2)*localCoords(1) + R(2,2)*localCoords(2);
    return retval;
  }

//! @brief Returns the vectors expressed in global coordinates.
const XC::Matrix &XC::ShellCrdTransf3dBase::getVectorGlobalCoordFromLocal(const Matrix &localCoords) const
  {
    const Matrix &R= getTrfMatrix();
    static Matrix retval;
    const size_t numPts= localCoords.noRows(); //Number of vectors to transform
    retval.resize(numPts,3);
    for(size_t i= 0;i<numPts;i++)
      {
        // retval = Rlj'*localCoords (Multiplica el vector por R traspuesta).
        retval(i,0)= R(0,0)*localCoords(i,0) + R(1,0)*localCoords(i,1) + R(2,0)*localCoords(i,2);
        retval(i,1)= R(0,1)*localCoords(i,0) + R(1,1)*localCoords(i,1) + R(2,1)*localCoords(i,2);
        retval(i,2)= R(0,2)*localCoords(i,0) + R(1,2)*localCoords(i,1) + R(2,2)*localCoords(i,2);
      }
    return retval;
  }

//! @brief Returns the vector expresado en local coordinates.
const XC::Vector &XC::ShellCrdTransf3dBase::getVectorLocalCoordFromGlobal(const Vector &globalCoords) const
  {
    static Vector vectorCoo(3);
    const Matrix &R= getTrfMatrix();
    vectorCoo[0]= R(0,0)*globalCoords[0] + R(0,1)*globalCoords[1] + R(0,2)*globalCoords[2];
    vectorCoo[1]= R(1,0)*globalCoords[0] + R(1,1)*globalCoords[1] + R(1,2)*globalCoords[2];
    vectorCoo[2]= R(2,0)*globalCoords[0] + R(2,1)*globalCoords[1] + R(2,2)*globalCoords[2];
    return vectorCoo;
  }

//! @brief Returns a vector to store the dbTags
//! of the class members.
XC::DbTagData &XC::ShellCrdTransf3dBase::getDbTagData(void) const
  {
    static DbTagData retval(3);
    return retval;
  }

//! @brief Sends object members through the communicator argument.
int XC::ShellCrdTransf3dBase::sendData(Communicator &comm)
  {
    int res=comm.sendVector(g1,getDbTagData(),CommMetaData(0));
    res+=comm.sendVector(g2,getDbTagData(),CommMetaData(1));
    res+=comm.sendVector(g3,getDbTagData(),CommMetaData(2));
    return res;
  }

//! @brief Receives object members through the communicator argument.
int XC::ShellCrdTransf3dBase::recvData(const Communicator &comm)
  {
    int res= comm.receiveVector(g1,getDbTagData(),CommMetaData(0));
    res+= comm.receiveVector(g2,getDbTagData(),CommMetaData(1));
    res+= comm.receiveVector(g3,getDbTagData(),CommMetaData(2));
    return res;    
  }

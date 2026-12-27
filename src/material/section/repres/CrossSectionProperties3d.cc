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
//CrossSectionProperties3d.cc

#include <material/section/repres/CrossSectionProperties3d.h>
#include "utility/utils/misc_utils/inertia.h"
#include "utility/geom/coo_sys/ref_sys/PrincipalAxes2D.h"
#include <domain/mesh/element/utils/Information.h>

#include <utility/matrix/Vector.h>
#include <utility/matrix/Matrix.h>
#include "utility/matrix/ID.h"
#include "domain/component/Parameter.h"
#include "material/section/SectionForceDeformation.h"
#include "material/ResponseId.h"
#include "utility/utils/misc_utils/colormod.h"

XC::Matrix XC::CrossSectionProperties3d::ks4(4,4);
XC::Matrix XC::CrossSectionProperties3d::ks6(6,6);

//! @brief Check values of inertia values.
bool XC::CrossSectionProperties3d::check_values(void)
  {
    bool retval= true;
    if(iy <= 0.0)
      {
        std::clog << Color::yellow << getClassName() << "::" << __FUNCTION__
		  << "; Input Iy <= 0.0 ... setting Iy to 1.0."
	          << Color::def << std::endl;
        iy= 1.0;
        retval= false;
      }
    if(j <= 0.0)
      {
        std::clog << Color::yellow << getClassName() << "::" << __FUNCTION__
		  << "; Input J <= 0.0 ... setting J to 1.0."
	          << Color::def << std::endl;
        j= 1.0;
        retval= false;
      }
    if(alpha_z <= 0.0)
      {
        std::clog << Color::yellow << getClassName() << "::" << __FUNCTION__
		  << "; Input alpha_z <= 0.0 ... setting alpha_z to 1.0."
	          << Color::def << std::endl;
        alpha_z= 1.0;
        retval= false;
      }
    if(retval) //it's ok so far.
      retval= CrossSectionProperties2d::check_values();
    return retval;
  }

//! @brief Constructor.
XC::CrossSectionProperties3d::CrossSectionProperties3d(void)
  : CrossSectionProperties2d(), iy(0), iyz(0), j(0), alpha_z(0) {}

//! @brief Constructor.
XC::CrossSectionProperties3d::CrossSectionProperties3d(double E_in, double A_in, double Iz_in, double Iy_in, double G_in, double J_in, double ay, double az, double r)
  : CrossSectionProperties2d(E_in, A_in, Iz_in, G_in, ay, r), iy(Iy_in),
    iyz(0), j(J_in), alpha_z(az)
  { check_values(); }

//! @brief Constructor.
XC::CrossSectionProperties3d::CrossSectionProperties3d(double EA_in, double EIz_in, double EIy_in, double GJ_in)
  : CrossSectionProperties2d(EA_in, EIz_in), iy(EIy_in), iyz(0), j(GJ_in), alpha_z(0)
  { check_values(); }

//! @brief Constructor.
XC::CrossSectionProperties3d::CrossSectionProperties3d(const SectionForceDeformation &section, const double &e, const double &iw, const double &g)
  : CrossSectionProperties2d(section, e, iw, g), iy(0.0), iyz(0.0), j(0.0), alpha_z(0)
  {
    const Matrix &sectTangent= section.getInitialTangent();
    const ResponseId &sectCode= section.getResponseType();
    for (int i=0; i<sectCode.Size(); i++)
      {
	int code = sectCode(i);
	switch(code)
	  {
	  case SECTION_RESPONSE_MY:
	    this->iy= sectTangent(i,i)/this->E();
	    break;
	  case SECTION_RESPONSE_VZ:
	    this->alpha_z = sectTangent(i,i)/(this->G()*this->A());
	    break;
	  case SECTION_RESPONSE_T:
	    this->j= sectTangent(i,i)/this->G();
	    break;
	  default:
	    break;
	  }
      }
  }


//! @brief Returns the angle between the principal axes and the local system.
double XC::CrossSectionProperties3d::getTheta(void) const
  { return theta_inertia(Iy(),Iz(),Iyz()); }

//! @brief Compute an approximation of the principal angle and check that
//! is smaller than the given tolerance.
bool XC::CrossSectionProperties3d::checkProductOfInertia(const double &tol) const
  {
    bool retval= true;
    const double eiyz= this->EIyz();
    // Compute an approximation of the principal angle relative to the
    // main moments of inertia (Ix and Iy):
    double denom= std::max(std::abs(this->EIz()-this->EIy()), tol*1e-1);
    const double approxPrincipalAngle= eiyz/denom;
    if(abs(approxPrincipalAngle)>tol) //Product of inertia not zero.
      {
	retval= false;
      }
    return retval;
  }

//! @brief Returns the major principal axis of inertia.
double XC::CrossSectionProperties3d::getI1(void) const
  { return I1_inertia(Iy(),Iz(),Iyz()); }

//! @brief Returns the minor principal axis of inertia.
double XC::CrossSectionProperties3d::getI2(void) const
  { return I2_inertia(Iy(),Iz(),Iyz()); }

//! @brief Returns the section gyration radius around the z axis.
double XC::CrossSectionProperties3d::getRadiusOfGyrationZ(void) const
  { return sqrt(this->Iz()/this->A()); }

//! @brief Return the ratio of bending to shear flexibility, phi = 12EIy/(G Avz L^2).  Zero when the
//! section has no shear flexibility, which makes every formula where this function is used collapse
//! to its Euler-Bernoulli form.
double XC::CrossSectionProperties3d::elasticBeamShearFactorZ(const double &L) const
  { return elastic_beam_shear_factor(this->E(), this->Iy(), this->G(), this->getAvz(), L); }

//! @brief Returns the section gyration radius around the y axis.
double XC::CrossSectionProperties3d::getRadiusOfGyrationY(void) const
  { return sqrt(this->Iy()/this->A()); }

//! @brief Returns the principal axis of inertia.
PrincipalAxes2D XC::CrossSectionProperties3d::getInertiaAxes(void) const
  {
    const Pos2d center_of_mass(0,0);
    return PrincipalAxes2D(center_of_mass,Iy(),Iz(),Iyz());
  }
//! @brief Returns principal axis I (strong).
Vector2d XC::CrossSectionProperties3d::getAxis1VDir(void) const
  { return getInertiaAxes().getAxis1VDir(); }
//! @brief Returns principal axis I (strong).
Vector2d XC::CrossSectionProperties3d::getVDirStrongAxis(void) const
  { return getInertiaAxes().getAxis1VDir(); }
//! @brief Returns principal axis II (weak).
Vector2d XC::CrossSectionProperties3d::getAxis2VDir(void) const
  { return getInertiaAxes().getAxis2VDir(); }
//! @brief Returns principal axis II (weak).
Vector2d XC::CrossSectionProperties3d::getVDirWeakAxis(void) const
  { return getInertiaAxes().getAxis2VDir(); }

//! @brief Returns the tangent stiffness matrix.
const XC::Matrix &XC::CrossSectionProperties3d::getSectionTangent4x4(void) const
  {
    ks4(0,0)= EA(); //Axial stiffness.
    ks4(1,1)= EIz(); //z bending stiffness.
    ks4(1,2)= ks4(2,1)= -EIyz(); //Contribution of the product of inertia.
    ks4(2,2)= EIy(); //y bending stiffness.
    ks4(3,3)= GJ(); //Torsional stiffness.
    return ks4;
  }

//! @brief Returns the initial tangent stiffness matrix.
const XC::Matrix &XC::CrossSectionProperties3d::getInitialTangent4x4(void) const
  { return getSectionTangent4x4(); }

//! @brief Returns the flexibility matrix.
const XC::Matrix &XC::CrossSectionProperties3d::getSectionFlexibility4x4(void) const
  {
    const double &eiy= this->EIy();
    const double &eiz= this->EIz();
    const double &eiyz= this->EIyz();
    const double eimax= std::max(eiz,eiy);
    if(std::abs(eiyz/eimax)<1e-5) // product of inertia is zero.
      {
	const double &ea= this->EA();
	const double &gj= this->GJ();
	if(ea==0.0)
	  {
	    std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		      << "; axial stiffness is zero, "
		      << Color::def << std::endl;
	    exit(-1);
	  }
	if(eiy==0.0)
	  {
	    std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		      << "; bending stiffness around y axis is zero, "
		      << Color::def << std::endl;
	    exit(-1);
	  }	
	if(eiz==0.0)
	  {
	    std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		      << "; bending stiffness around z axis is zero, "
		      << Color::def << std::endl;
	    exit(-1);
	  }	
	if(gj==0.0)
	  {
	    std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		      << "; torsional stiffness is zero, "
		      << Color::def << std::endl;
	    exit(-1);
	  }
        ks4(0,0)= 1.0/ea;
        ks4(1,1)= 1.0/eiz;
        ks4(2,2)= 1.0/eiy;
        ks4(3,3)= 1.0/gj;
      }
    else //product of inertia not zero.
      {
        getSectionTangent4x4();
        ks4(0,0)= 1.0/ks4(0,0);
        const double a= ks4(1,1); const double b= ks4(1,2);
        const double c= ks4(2,2);
        const double d= 1/(a*c-b*b);
        ks4(1,1)= c/d; ks4(1,2)=ks4(2,1)= -b/d;
        ks4(2,2)= a/d;
        ks4(3,3)= 1.0/ks4(3,3);
      }
    return ks4;
  }

//! @brief Returns the initial flexibility matrix.
const XC::Matrix &XC::CrossSectionProperties3d::getInitialFlexibility4x4(void) const
  { return getSectionFlexibility4x4(); }

//! @brief Returns the tangent stiffness matrix.
const XC::Matrix &XC::CrossSectionProperties3d::getSectionTangent6x6(void) const
  {
    ks6(0,0) = EA(); //Axial stiffness.
    ks6(1,1) = EIz(); //z bending stiffness.
    ks4(1,3)= ks4(3,1)= -EIyz(); //Contribution of the product of inertia.
    ks6(3,3) = EIy(); //y bending stiffness.
    ks6(5,5) = GJ(); //Torsional stiffness.

    const double GAY = GAAlphaY(); // Shear stiffness.
    ks6(2,2)= GAY;
    const double GAZ = GAAlphaZ(); // Shear stiffness.
    ks6(4,4)= GAZ;
    return ks6;
  }

//! @brief Returns the initial tangent stiffness matrix.
const XC::Matrix &XC::CrossSectionProperties3d::getInitialTangent6x6(void) const
  { return getSectionTangent6x6(); }

//! @brief Returns the flexibility matrix.
const XC::Matrix &XC::CrossSectionProperties3d::getSectionFlexibility6x6(void) const
  {
    const double &eiy= this->EIy();
    const double &eiz= this->EIz();
    const double &eiyz= this->EIyz();
    const double eimax= std::max(EIz(),EIy());
    if(std::abs(eiyz/eimax)<1e-5) // null product of inertia.
      {
	const double &ea= this->EA();
	const double &gj= this->GJ();
        const double GAY= 1.0/GAAlphaY();
        const double GAZ= 1.0/GAAlphaZ();
	
	if(ea==0.0)
	  {
	    std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		      << "; axial stiffness is zero, "
		      << Color::def << std::endl;
	    exit(-1);
	  }
	if(GAY==0.0)
	  {
	    std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		      << "; shear stiffness along y axis is zero, "
		      << Color::def << std::endl;
	    exit(-1);
	  }	
	if(GAZ==0.0)
	  {
	    std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		      << "; shear stiffness along z axis is zero, "
		      << Color::def << std::endl;
	    exit(-1);
	  }	
	if(gj==0.0)
	  {
	    std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		      << "; torsional stiffness is zero, "
		      << Color::def << std::endl;
	    exit(-1);
	  }
	if(eiy==0.0)
	  {
	    std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		      << "; bending stiffness around y axis is zero, "
		      << Color::def << std::endl;
	    exit(-1);
	  }	
	if(eiz==0.0)
	  {
	    std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		      << "; bending stiffness around z axis is zero, "
		      << Color::def << std::endl;
	    exit(-1);
	  }	
        ks6(0,0)= 1.0/ea;
        ks6(1,1)= 1.0/eiz;
        ks6(3,3)= 1.0/eiy;
        ks6(5,5)= 1.0/gj;
  
        ks6(2,2)= 1/GAY;
        ks6(4,4)= 1/GAZ;
      }
    else //product of inertia NO nulo.
      {
        this->getSectionTangent6x6();
        ks6(0,0)= 1.0/ks6(0,0);
        const double a= ks6(1,1); const double b= ks6(1,3);
        const double c= ks6(3,3);
        const double d= 1/(a*c-b*b);
        ks6(1,1)= c/d; ks6(1,3)=ks6(3,1)= -b/d;
        ks6(3,3)= a/d;

        ks6(5,5)= 1.0/ks6(5,5);

        ks6(2,2)= 1/ks6(2,2);
        ks6(4,4)= 1/ks6(4,4);
      }

    return ks6;
  }

//! @brief Returns the initial flexibility matrix.
const XC::Matrix &XC::CrossSectionProperties3d::getInitialFlexibility6x6(void) const
  { return getSectionFlexibility6x6(); }


//! @brief Counterclockwise rotation of the section by the angle being passed as parameter.
void XC::CrossSectionProperties3d::rotate(const double &theta)
  {
    const double &iiy= Iy();
    const double &iiz= Iz();
    const double &iiyz= Iyz();
    const double media_suma= (iiy+iiz)/2;
    const double media_resta= (iiy-iiz)/2;
    const double dosTheta= 2*theta;
    const double cos2theta= cos(dosTheta);
    const double sin2theta= sin(dosTheta);
    setIy(media_suma+media_resta*cos2theta-iiyz*sin2theta);
    setIz(media_suma-media_resta*cos2theta+iiyz*sin2theta);
    setIyz(media_resta*sin2theta+iiyz*cos2theta);
  }


int XC::CrossSectionProperties3d::setParameter(const std::vector<std::string> &argv,Parameter &param,SectionForceDeformation *scc)
  {
    if(argv[0] == "Iz")
      {
        param.setValue(Iz());
        return param.addObject(3,scc);
      }
    else if(argv[0] == "Iy")
      {
        param.setValue(Iy());
        return param.addObject(4,scc);
      }
    else if(argv[0] == "J")
      {
        param.setValue(J());
        return param.addObject(6,scc);
      }
    else if(argv[0] == "alpha_z")
      {
        param.setValue(AlphaZ());
        return param.addObject(7,scc);
      }
    else 
      return CrossSectionProperties2d::setParameter(argv,param,scc);
  }

int XC::CrossSectionProperties3d::updateParameter(int parameterID, Information &info)
  {
    switch (parameterID)
      {
      case 4:
        iy= info.theDouble;
        return 0;
      case 6:
        j= info.theDouble;
        return 0;
      case 7:
        alpha_z= info.theDouble;
        return 0;
      default:
        return CrossSectionProperties2d::updateParameter(parameterID,info);
      }
  }

//! @brief Returns a vector to store the dbTags
//! of the class members.
XC::DbTagData &XC::CrossSectionProperties3d::getDbTagData(void) const
  {
    static DbTagData retval(3);
    return retval;
  }

//! @brief Send members through the communicator argument.
int XC::CrossSectionProperties3d::sendData(Communicator &comm)
  {
    int res= CrossSectionProperties2d::sendData(comm);
    res+= comm.sendDoubles(iy,iyz,j,alpha_z,getDbTagData(),CommMetaData(2));
    return res;
  }

//! @brief Receives members through the communicator argument.
int XC::CrossSectionProperties3d::recvData(const Communicator &comm)
  {
    int res= CrossSectionProperties2d::recvData(comm); 
    res+= comm.receiveDoubles(iy,iyz,j,alpha_z,getDbTagData(),CommMetaData(2));
    return res;
  }

//! @brief Return a Python dictionary with the object members values.
boost::python::dict XC::CrossSectionProperties3d::getPyDict(void) const
  {
    boost::python::dict retval= CrossSectionProperties2d::getPyDict();
    retval["iy"]= this->iy;
    retval["iyz"]= this->iyz;
    retval["j"]= this->j;
    retval["alpha_z"]= this->alpha_z;
    return retval;
  }

//! @brief Set the values of the object members from a Python dictionary.
void XC::CrossSectionProperties3d::setPyDict(const boost::python::dict &d)
  {
    CrossSectionProperties2d::setPyDict(d);
    this->iy= boost::python::extract<double>(d["iy"]);
    this->iyz= boost::python::extract<double>(d["iyz"]);
    this->j= boost::python::extract<double>(d["j"]);
    this->alpha_z= boost::python::extract<double>(d["alpha_z"]);
  }

//! @brief Sends object through the communicator argument.
int XC::CrossSectionProperties3d::sendSelf(Communicator &comm)
  {
    setDbTag(comm);
    const int dataTag= getDbTag();
    inicComm(3);
    int res= sendData(comm);

    res+= comm.sendIdData(getDbTagData(),dataTag);
    if(res < 0)
      std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		<< "; failed to send data."
	        << Color::def << std::endl;
    return res;
  }

//! @brief Receives object through the communicator argument.
int XC::CrossSectionProperties3d::recvSelf(const Communicator &comm)
  {
    inicComm(3);
    const int dataTag= getDbTag();
    int res= comm.receiveIdData(getDbTagData(),dataTag);

    if(res<0)
      std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		<< "; failed to receive ids."
	        << Color::def << std::endl;
    else
      {
        //setTag(getDbTagDataPos(0));
        res+= recvData(comm);
        if(res<0)
          std::cerr << Color::red << getClassName() << "::" << __FUNCTION__
		    << "; failed to receive data."
		    << Color::def << std::endl;
      }
    return res;
  }

//! @brief Print stuff.
void XC::CrossSectionProperties3d::Print(std::ostream &s, int flag) const
  {
    if(flag == 2)
      {}
    else
      {
        s << "CrossSectionProperties3d, E: " << E() << std::endl;
        s << "\t A: " << A() << std::endl
	  << "\t Iz: " << Iz() << std::endl
	  << "\t Iy: " << Iy() << std::endl
	  << "\t Iyz: " << Iyz() << std::endl
	  << "\t J: " << J()<< std::endl
	  << "\t alpha_y: " << AlphaY()
	  << "\t alpha_z: " << AlphaZ();
      }
  }


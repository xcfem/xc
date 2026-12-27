//----------------------------------------------------------------------------
//  XC program; finite element analysis code
//  for structural analysis and design.
//
//  Copyright (C)  Luis C. Pérez Tato
//
//  XC is free software: you can redistribute it and/or modify 
//  it under the terms of the GNU General Public License as published by
//  the Free Software Foundation, either version 3 of the License, o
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
//python_interface.tcc

const double &(XC::CrossSectionProperties1d::*getE)(void) const= &XC::CrossSectionProperties1d::E;
const double &(XC::CrossSectionProperties1d::*getA)(void) const= &XC::CrossSectionProperties1d::A;
const double &(XC::CrossSectionProperties1d::*getIw)(void) const= &XC::CrossSectionProperties1d::Iw;
class_<XC::CrossSectionProperties1d, bases<CommandEntity> >("CrossSectionProperties1d")
  .add_property("dimension", &XC::CrossSectionProperties1d::getDimension,"Section dimension (1, 2 or 3).")
  .add_property("E", make_function( getE, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties1d::setE,"Elastic modulus.")
  .add_property("A", make_function( getA, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties1d::setA,"Area.")
  .add_property("rho", &XC::CrossSectionProperties1d::getRho, &XC::CrossSectionProperties1d::setRho,"Material density.")
  .add_property("Iw", make_function( getIw, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties1d::setIw,"Warping constant.")
  .add_property("linearRho", &XC::CrossSectionProperties1d::getLinearRho, &XC::CrossSectionProperties1d::setLinearRho,"Material linear density.")
  .def("EA", &XC::CrossSectionProperties1d::EA, "Tensional stiffness.")
  .def("EIw", &XC::CrossSectionProperties1d::EIw, "Warping stiffness.")
  .def(self_ns::str(self_ns::self))
  ;

const double &(XC::CrossSectionProperties2d::*getG)(void) const= &XC::CrossSectionProperties2d::G;
const double &(XC::CrossSectionProperties2d::*getAlpha)(void) const= &XC::CrossSectionProperties2d::Alpha;
const double &(XC::CrossSectionProperties2d::*getI)(void) const= &XC::CrossSectionProperties2d::I;
class_<XC::CrossSectionProperties2d, bases<XC::CrossSectionProperties1d> >("CrossSectionProperties2d")
  .add_property("G", make_function( getG, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties2d::setG,"Shear modulus.")
  .def("getAlpha", make_function( getAlpha, return_value_policy<return_by_value>() ),"Get the shear reduction factor.")
  .def("setAlpha", &XC::CrossSectionProperties2d::setAlpha,"Set the shear reduction factor.")
  .add_property("Alpha", make_function( getAlpha, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties2d::setAlpha,"Get/set the shear reduction factor.")
  .def("getAvy", &XC::CrossSectionProperties2d::getAvy, "Get the shear area.")
  .def("setAvy", &XC::CrossSectionProperties2d::setAvy, "Set the shear area.")
  .add_property("I", make_function( getI, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties2d::setI, "Moment of inertia.")
  .add_property("i", &XC::CrossSectionProperties2d::getRadiusOfGyration, "Radius of gyration.")
  .def("EI", &XC::CrossSectionProperties2d::EI, "Flexural stiffness.")
  .def("setI", &XC::CrossSectionProperties2d::setI, "Set moment of inertia value.") 
  .def(self_ns::str(self_ns::self))
  ;

const double &(XC::CrossSectionProperties3d::*getIz)(void) const= &XC::CrossSectionProperties3d::Iz;
const double &(XC::CrossSectionProperties3d::*getIy)(void) const= &XC::CrossSectionProperties3d::Iy;
const double &(XC::CrossSectionProperties3d::*getIyz)(void) const= &XC::CrossSectionProperties3d::Iyz;
const double &(XC::CrossSectionProperties3d::*getJ)(void) const= &XC::CrossSectionProperties3d::J;
const double &(XC::CrossSectionProperties3d::*getAlphaY)(void) const= &XC::CrossSectionProperties3d::AlphaY;
const double &(XC::CrossSectionProperties3d::*getAlphaZ)(void) const= &XC::CrossSectionProperties3d::AlphaZ;
class_<XC::CrossSectionProperties3d, bases<XC::CrossSectionProperties2d> >("CrossSectionProperties3d")
  .add_property("Iz", make_function( getIz, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties3d::setIz, "Get/set the moment of inertia around z axis.")
  .add_property("Iy", make_function( getIy, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties3d::setIy, "Get/set the moment of inertia around y axis.")
  .add_property("Iyz", make_function( getIyz, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties3d::setIyz, "Get/set the yz product of inertia.")
  .add_property("iz", &XC::CrossSectionProperties3d::getRadiusOfGyrationZ, "Radius of gyration about z axis.")
  .add_property("iy", &XC::CrossSectionProperties3d::getRadiusOfGyrationY, "Radius of gyration about y axis.")
  .add_property("J", make_function( getJ, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties3d::setJ)
// Y shear.
  .def("getAlphaY", make_function( getAlphaY, return_value_policy<return_by_value>() ),"Get the shear reduction factor on y axis.")
  .def("setAlphaY", &XC::CrossSectionProperties3d::setAlphaY,"Set the shear reduction factor on y axis.")
  .add_property("AlphaY", make_function( getAlphaY, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties3d::setAlphaY,"Shear reduction factor on y axis.")
  .def("getAvy", &XC::CrossSectionProperties3d::getAvy, "Get the shear area on y axis.")
  .def("setAvy", &XC::CrossSectionProperties3d::setAvy, "Set the shear area on y axis.")
// Z shear.
  .def("getAlphaZ", make_function( getAlphaZ, return_value_policy<return_by_value>() ),"Get the shear reduction factor on z axis.")
  .def("setAlphaZ", &XC::CrossSectionProperties3d::setAlphaZ,"Set the shear reduction factor on z axis.")
  .add_property("AlphaZ", make_function( getAlphaZ, return_value_policy<return_by_value>() ), &XC::CrossSectionProperties3d::setAlphaZ,"Shear reduction factor on z axis.")
  .def("getAvz", &XC::CrossSectionProperties3d::getAvz, "Get the shear area on z axis.")
  .def("setAvz", &XC::CrossSectionProperties3d::setAvz, "Set the shear area on z axis.")

  .def("EA", &XC::CrossSectionProperties3d::EA, "Tensional stiffness.")
  .def("GAy", &XC::CrossSectionProperties3d::GAAlphaY, "Shear stiffness along y axis.")
  .def("GAz", &XC::CrossSectionProperties3d::GAAlphaZ, "Shear stiffness along z axis.")
  .def("EIz", &XC::CrossSectionProperties3d::EIz, "Flexural stiffness around z axis.")
  .def("EIy", &XC::CrossSectionProperties3d::EIy, "Flexural stiffness around y axis.")
  .def("GJ", &XC::CrossSectionProperties3d::GJ, "Torsional stiffness.")
  .def("rotate",&XC::CrossSectionProperties3d::rotate,"Rotate section (deprecated).")
.def("getI1",&XC::CrossSectionProperties3d::getI1, "Get the major principal moment of inertia.")
  .def("getI2",&XC::CrossSectionProperties3d::getI2, "Get the minor principal moment of inertia.")
  .def("getAxis1VDir",&XC::CrossSectionProperties3d::getAxis1VDir, "Get the major principal axis of inertia.")
  .def("getAxis2VDir",&XC::CrossSectionProperties3d::getAxis2VDir, "Get the minor principal axis of inertia.")
  .def("getVDirStrongAxis",&XC::CrossSectionProperties3d::getVDirStrongAxis, "Get the direction of the section strong axis.")
  .def("getVDirWeakAxis",&XC::CrossSectionProperties3d::getVDirWeakAxis, "Get the direction of the section weak axis.")
  ;

XC::Material *(XC::DiscretBase::*getMaterialPtr)(void) const= &XC::DiscretBase::getMaterialPtr;
class_<XC::DiscretBase, bases<NamedEntity>, boost::noncopyable >("DiscretBase", no_init)
  .def("getMaxY",&XC::DiscretBase::getMaxY,"Returns y coordinate maximum value.")
  .def("getMaxZ",&XC::DiscretBase::getMaxZ,"Returns z coordinate maximum value.")
  .def("getMinY",&XC::DiscretBase::getMinY,"Returns y coordinate minimum value.")
  .def("getMinZ",&XC::DiscretBase::getMinZ,"Returns z coordinate minimum value.")
  .def("getMaterial",make_function(getMaterialPtr,return_internal_reference<>()), "returns a pointer to the material.")
  .def("clear", &XC::DiscretBase::clear,"Clear the objects members.")
  ;

class_<XC::SectionMassProperties, bases<CommandEntity>, boost::noncopyable >("SectionMassProperties", no_init)
  .def("getAreaGrossSection",&XC::SectionMassProperties::getAreaGrossSection,"Returns region's gross section.")
  .def("getCenterOfMassGrossSection",&XC::SectionMassProperties::getCenterOfMassGrossSection,"Returns center of gravity of gross section.")
  .def("getIyGrossSection",&XC::SectionMassProperties::getIyGrossSection,"Inertia of the gross section about an axis parallel to y through his center of gravity.")
  .def("getIzGrossSection",&XC::SectionMassProperties::getIzGrossSection,"Inertia of the gross section about an axis parallel to z through his center of gravity.")
  .def("getPyzGrossSection",&XC::SectionMassProperties::getPyzGrossSection,"Product of inertia of the gross section about y and z axis through his center of gravity.")

  .def("getIxGrossSection",&XC::SectionMassProperties::getIxGrossSection,"Inertia of the gross section about an axis parallel to x through his center of gravity.")
  .def("getTheta_pGrossSection",&XC::SectionMassProperties::getTheta_pGrossSection,"Agle of the principal axis of inertia of the gross section with respect of current axis.")
.def("getIAxisDir_aGrossSection",&XC::SectionMassProperties::getIAxisDir_aGrossSection,"Direction of a principal axis of inertia of the gross section with respect of current axis.")
  .def("getIAxisDir_bGrossSection",&XC::SectionMassProperties::getIAxisDir_bGrossSection,"Direction of the other principal axis of inertia of the gross section with respect of current axis.")
  .def("getI1GrossSection",&XC::SectionMassProperties::getI1GrossSection,"Major principal moment of inertia of the gross section.")
  .def("getI2GrossSection",&XC::SectionMassProperties::getI2GrossSection,"Minor principal moment of inertia of the gross section.")
  .def("getInertiaAxesGrossSection",&XC::SectionMassProperties::getInertiaAxesGrossSection,"Principal axis of inertia of the gross section.")
  .def("getAxis1VDirGrossSection",&XC::SectionMassProperties::getAxis1VDirGrossSection,"Direction of the major principal axis of inertia of the gross section.")
  .def("getVDirStrongAxisGrossSection",&XC::SectionMassProperties::getVDirStrongAxisGrossSection,"Direction of the major principal axis of inertia of the gross section.")
.def("getAxis2VDirGrossSection",&XC::SectionMassProperties::getAxis2VDirGrossSection,"Direction of the minor principal axis of inertia of the gross section.")
  .def("getVDirWeakAxisGrossSection",&XC::SectionMassProperties::getVDirWeakAxisGrossSection,"Direction of the minor principal axis of inertia of the gross section.")
//.def("getIGrossSection",&XC::SectionMassProperties::getIGrossSection)
//.def("getIGrossSection",&XC::SectionMassProperties::getIGrossSection)
//.def("getIGrossSection",&XC::SectionMassProperties::getIGrossSection)
//.def("getIGrossSection",&XC::SectionMassProperties::getIGrossSection)
  .def("getIOGrossSection",&XC::SectionMassProperties::getIOGrossSection)
//.def("getIGrossSection",&XC::SectionMassProperties::getIGrossSection)
//.def("getIGrossSection",&XC::SectionMassProperties::getIGrossSection)

  .def("getAreaHomogenizedSection",&XC::SectionMassProperties::getAreaHomogenizedSection,"Returns region's homogenized section.")
  .def("getCenterOfMassHomogenizedSection",&XC::SectionMassProperties::getCenterOfMassHomogenizedSection,"Returns center of gravity of homogenized section.")
  .def("getIyHomogenizedSection",&XC::SectionMassProperties::getIyHomogenizedSection,"Inertia of the homogenized section about an axis parallel to y through his center of gravity.")
  .def("getIzHomogenizedSection",&XC::SectionMassProperties::getIzHomogenizedSection,"Inertia of the homogenized section about an axis parallel to z through his center of gravity.")
  .def("getPyzHomogenizedSection",&XC::SectionMassProperties::getPyzHomogenizedSection,"Product of inertia of the homogenized section about y and z axis through his center of gravity.")

  .def("getIxHomogenizedSection",&XC::SectionMassProperties::getIxHomogenizedSection,"Inertia of the homogenized section about an axis parallel to x through his center of gravity.")
  .def("getTheta_pHomogenizedSection",&XC::SectionMassProperties::getTheta_pHomogenizedSection,"Agle of the principal axis of inertia of the homogenized section with respect of current axis.")
  .def("getIAxisDir_aHomogenizedSection",&XC::SectionMassProperties::getIAxisDir_aHomogenizedSection,"Direction of a principal axis of inertia of the homogenized section with respect of current axis.")
  .def("getIAxisDir_bHomogenizedSection",&XC::SectionMassProperties::getIAxisDir_bHomogenizedSection,"Direction of the other principal axis of inertia of the homogenized section with respect of current axis.")
  .def("getI1HomogenizedSection",&XC::SectionMassProperties::getI1HomogenizedSection,"Major principal moment of inertia of the homogenized section.")
  .def("getI2HomogenizedSection",&XC::SectionMassProperties::getI2HomogenizedSection,"Minor principal moment of inertia of the homogenized section.")
  .def("getInertiaAxesHomogenizedSection",&XC::SectionMassProperties::getInertiaAxesHomogenizedSection,"Principal axis of inertia of the homogenized section.")
  .def("getAxis1VDirHomogenizedSection",&XC::SectionMassProperties::getAxis1VDirHomogenizedSection,"Direction of the major principal axis of inertia of the homogenized section.")
  .def("getVDirStrongAxisHomogenizedSection",&XC::SectionMassProperties::getVDirStrongAxisHomogenizedSection,"Direction of the major principal axis of inertia of the homogenized section.")
  .def("getAxis2VDirHomogenizedSection",&XC::SectionMassProperties::getAxis2VDirHomogenizedSection,"Direction of the minor principal axis of inertia of the homogenized section.")
  .def("getVDirWeakAxisHomogenizedSection",&XC::SectionMassProperties::getVDirWeakAxisHomogenizedSection,"Direction of the minor principal axis of inertia of the homogenized section.")
//.def("getIHomogenizedSection",&XC::SectionMassProperties::getIHomogenizedSection)
//.def("getIHomogenizedSection",&XC::SectionMassProperties::getIHomogenizedSection)
//.def("getIHomogenizedSection",&XC::SectionMassProperties::getIHomogenizedSection)
//.def("getIHomogenizedSection",&XC::SectionMassProperties::getIHomogenizedSection)
  .def("getIOHomogenizedSection",&XC::SectionMassProperties::getIOHomogenizedSection)
//.def("getIHomogenizedSection",&XC::SectionMassProperties::getIHomogenizedSection)
//.def("getIHomogenizedSection",&XC::SectionMassProperties::getIHomogenizedSection)

  .def("getCrossSectionProperties3d",&XC::SectionMassProperties::getCrossSectionProperties3d)
  .def("getCrossSectionProperties2d",&XC::SectionMassProperties::getCrossSectionProperties2d)
  ;

#include "cell/python_interface.tcc"
#include "section_geometry/python_interface.tcc"
#include "section/python_interface.tcc"

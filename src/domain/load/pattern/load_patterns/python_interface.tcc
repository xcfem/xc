//----------------------------------------------------------------------------
//  XC program; finite element analysis code
//  for structural analysis and design.
//
//  Copyright (C)  Luis C. Pérez Tato
//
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
//python_interface.tcc

class_<XC::EQBasePattern, bases<XC::LoadPattern>, boost::noncopyable >("EQBasePattern", no_init);

class_<XC::EarthquakePattern , bases<XC::EQBasePattern>, boost::noncopyable >("EarthquakePattern", no_init);

class_<XC::UniformExcitation, bases<XC::EarthquakePattern>, boost::noncopyable >("UniformExcitation", no_init)
  .add_property("motionRecord", make_function( &XC::UniformExcitation::getGroundMotionRecord, return_internal_reference<>()),"Ground motion data.")
  // Degree of freedom.
  .def("setDof", &XC::UniformExcitation::setDof,"Set the dof corresponding to the ground motion.")
  .def("getDof", &XC::UniformExcitation::getDof,"Get the dof corresponding to the ground motion.")
  .add_property("dof", &XC::UniformExcitation::getDof, &XC::UniformExcitation::setDof,"Get/set the dof corresponding to the ground motion.")
  // Initial velocity.
  .add_property("setInitialVelocity", &XC::UniformExcitation::setInitialVelocity,"Sset the initial velocity, should be neg of ug dot(0).")
  .add_property("getInitialVelocity", &XC::UniformExcitation::getInitialVelocity,"Get the initial velocity, should be neg of ug dot(0).")
  .add_property("initialVelocity", &XC::UniformExcitation::getInitialVelocity, &XC::UniformExcitation::setInitialVelocity,"Get/set the initial velocity, should be neg of ug dot(0).")
  // Factor applied to the signal.
  .def("setFactor", &XC::UniformExcitation::setFactor,"Set the signal multiplication factor.")
  .def("getFactor", &XC::UniformExcitation::getFactor,"Get the signal multiplication factor.")
  .add_property("factor", &XC::UniformExcitation::getFactor, &XC::UniformExcitation::setFactor,"Get/set the signal multiplication factor.")
  ;

class_<XC::MultiSupportPattern, bases<XC::EQBasePattern>, boost::noncopyable >("MultiSupportPattern", no_init);

class_<XC::PBowlLoading , bases<XC::LoadPattern>, boost::noncopyable >("PBowlLoading", no_init);



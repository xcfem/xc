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
/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */
                                                                        
// $Revision: 1.1 $
// $Date: 2006/03/03 18:52:40 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/uniaxial/Concrete02.cpp,v $
                                                                      
// Written: fmk
// Created: 03/06
//
// Description: This file contains the class implementation of Concrete02. 
// This Concrete02 is based on an f2c of the FEDEAS material
// Concr2.f which is:
//-----------------------------------------------------------------------
// concrete model with damage modulus    
//       by MOHD YASSIN (1993)
// adapted to FEDEAS material library
// by D. Sze and Filip C. Filippou in 1994
//-----------------------------------------------------------------------


#include <material/uniaxial/concrete/Concrete02.h>
#include <cfloat>

void XC::Concrete02::setup_parameters(void)
  {
    hstvP.ecmin= 0.0;
    hstvP.dept= 0.0;

    const double initTang= getInitialTangent();
    hstvP.setup_parameters(initTang);
    hstv.setup_parameters(initTang);
  }

//! @brief Default constructor.
XC::Concrete02::Concrete02(int tag):
  RawConcrete(tag, MAT_TAG_Concrete02),
  fpcu(0.0), rat(0.0), ft(0.0), Ets(0.0)
  {
    setup_parameters();
  }

//! @brief Default constructor.
XC::Concrete02::Concrete02(int tag, int classTag):
  RawConcrete(tag, classTag),
  fpcu(0.0), rat(0.0), ft(0.0), Ets(0.0)
  {
    setup_parameters();
  }

//! @brief Constructor.
//! @param tag: material identifier.
//! @param classTag: material class identifier.
//! @param _fpc: concrete compressive strength at 28 days (compression is negative).
//! @param _epsc0: concrete strain at maximum strength.
//! @param _fpcu: concrete crushing strength.
//! @param _epsU: concrete strain at crushing strength.
//! @param _lambda: ratio between unloading slope at epscu and initial slope.
//! @param _ft : tensile strength.
//! @param _Ets : tension softening stiffness (absolute value) (slope of the linear tension softening branch).
XC::Concrete02::Concrete02(int tag, int classTag, double _fpc, double _epsc0,
			   double _fpcu, double _epscu, double _rat,
			   double _ft, double _Ets)
  :  RawConcrete(tag, classTag,_fpc,_epsc0,_epscu),
     fpcu(_fpcu), rat(_rat), ft(_ft), Ets(_Ets)
  {
    setup_parameters();
  }

//! @brief Constructor.
//! @param tag: material identifier.
//! @param _fpc: concrete compressive strength at 28 days (compression is negative).
//! @param _epsc0: concrete strain at maximum strength.
//! @param _fpcu: concrete crushing strength.
//! @param _epsU: concrete strain at crushing strength.
//! @param _lambda: ratio between unloading slope at epscu and initial slope.
//! @param _ft : tensile strength.
//! @param _Ets : tension softening stiffness (absolute value) (slope of the linear tension softening branch).
XC::Concrete02::Concrete02(int tag, double _fpc, double _epsc0, double _fpcu,
			   double _epscu, double _rat, double _ft, double _Ets)
  :  RawConcrete(tag, MAT_TAG_Concrete02,_fpc,_epsc0,_epscu),
     fpcu(_fpcu), rat(_rat), ft(_ft), Ets(_Ets)
  {
    setup_parameters();
  }

XC::UniaxialMaterial* XC::Concrete02::getCopy(void) const
  { return new Concrete02(*this); }

//! @brief Assigns concrete compressive strength.
void XC::Concrete02::setFpcu(const double &d)
  {
    fpcu= d;
    if(fpcu > 0.0)
      {
        fpcu= -fpcu;
        std::cerr << getClassName() << "::" << __FUNCTION__
		  << "; Warning!, compressive strength must be negative."
		  << std::endl;
      }
  }

//! @brief Returns concrete compressive strength.
double XC::Concrete02::getFpcu(void) const
  { return fpcu; }

//! @brief Assigns concrete tensile strength.
void XC::Concrete02::setFt(const double &d)
  {
    ft= d;
    if(ft < 0.0)
      {
        ft= -ft;
        std::cerr << getClassName() << "::" << __FUNCTION__
		  << "; Warning!, tensile strength must be positive."
		  << std::endl;
      }
  }

//! @brief Returns concrete tensile strength.
double XC::Concrete02::getFt(void) const
  { return ft; }

//! @brief Set the tension softening stiffness (absolute value) (slope of the linear tension softening branch).
void XC::Concrete02::setEts(const double &d)
  {
    Ets= d;
    if(Ets < 0.0)
      {
        Ets= -Ets;
        std::cerr << getClassName() << "::" << __FUNCTION__
		  << "; warning!, tensile softening stiffness must be positive (absolute value)."
		  << std::endl;
      }
  }

//! @brief Returns the tension softening stiffness (absolute value) (slope of the linear tension softening branch).
double XC::Concrete02::getEts(void) const
  { return Ets; }

//! @brief ratio between unloading slope at epscu and initial slope
void XC::Concrete02::setLambda(const double &d)
  { rat= d; }

//! @brief Returns concrete tensile strength.
double XC::Concrete02::getLambda(void) const
  { return rat; }


int XC::Concrete02::setTrialStrain(double trialStrain, double strainRate)
  {
    const double ec0= getInitialTangent();

    // retrieve committed history variables
    hstv.ecmin= hstvP.ecmin;
    hstv.dept= hstvP.dept;

    // calculate current strain
    hstv.eps= trialStrain;
    const double deps= hstv.eps - hstvP.eps;

    if(fabs(deps) < DBL_EPSILON)
      return this->revertToLastCommit(); // Restore committed Concrete02 state on early return (following S. Mazzoni OpenSees PR #1837).

    // if the current strain is less than the smallest previous strain 
    // call the monotonic envelope in compression and reset minimum strain 
    if(hstv.eps < hstv.ecmin) // more compression.
      {
        this->Compr_Envlp(hstv.eps, hstv.sig, hstv.e);
        hstv.ecmin= hstv.eps;
      }
    else // less compression.
      {
        // else, if the current strain is between the minimum strain and ept 
        // (which corresponds to zero stress) the material is in the unloading- 
        // reloading branch and the stress remains between sigmin and sigmax 
    
        // calculate strain-stress coordinates of point R that determines 
        // the reloading slope according to Fig.2.11 in EERC Report 
        // (corresponding equations are 2.31 and 2.32 
        // the strain of point R is epsR and the stress is sigmR 
    
        const double epsr= (fpcu - rat * ec0 * epscu) / (ec0 * (1.0 - rat));
        const double sigmr= ec0 * epsr;
    
        // calculate the previous minimum stress sigmm from the minimum 
        // previous strain hstv.ecmin and the monotonic envelope in compression 
    
        double sigmm;
        double dumy;
        this->Compr_Envlp(hstv.ecmin, sigmm, dumy);
    
        // calculate current reloading slope Er (Eq. 2.35 in EERC Report) 
        // calculate the intersection of the current reloading slope Er 
        // with the zero stress axis (variable ept) (Eq. 2.36 in EERC Report) 
    
        const double er= (sigmm - sigmr) / (hstv.ecmin - epsr);
        const double ept= hstv.ecmin - sigmm / er;
    
        if(hstv.eps <= ept)
          {
            const double sigmin= sigmm + er * (hstv.eps - hstv.ecmin);
            const double sigmax= er * .5f * (hstv.eps - ept);
            hstv.sig= hstvP.sig + ec0 * deps;
            hstv.e= ec0;
	    hstv.cutStress(sigmin,sigmax,er);
          }
        else
          {
            // else, if the current strain is between ept and epn 
            // (which corresponds to maximum remaining tensile strength) 
            // the response corresponds to the reloading branch in tension 
            // Since it is not saved, calculate the maximum remaining tensile 
            // strength sicn (Eq. 2.43 in EERC Report) 
      
            // calculate first the strain at the peak of the tensile stress-strain 
            // relation epn (Eq. 2.42 in EERC Report) 
      
            const double epn= ept + hstv.dept;
            double sicn;
            if(hstv.eps <= epn)
              {
                this->Tens_Envlp(hstv.dept, sicn, hstv.e);
                if(hstv.dept != 0.0)
                  { hstv.e= sicn / hstv.dept; }
                else
                  { hstv.e= ec0; }
                hstv.sig= hstv.e * (hstv.eps - ept);
              }
            else
              {
                // else, if the current strain is larger than epn the response 
                // corresponds to the tensile envelope curve shifted by ept 
                const double epstmp= hstv.eps - ept;
                this->Tens_Envlp(epstmp, hstv.sig, hstv.e);
                hstv.dept= hstv.eps - ept;
              }
          }
      }
    return 0;
  }



//! @brief Commit the state of the material.
int XC::Concrete02::commitState(void)
  {
    hstvP= hstv;
    return 0;
  }

int XC::Concrete02::revertToLastCommit(void)
  {
    hstv= hstvP;
    return 0;
  }

//! @brief Revert the material to its initial state.
int XC::Concrete02::revertToStart(void)
  {
    int retval= RawConcrete::revertToStart();
    setup_parameters();
    return retval;
  }

//! @brief Send object members through the communicator argument.
int XC::Concrete02::sendData(Communicator &comm)
  {
    int res= RawConcrete::sendData(comm);
    res+= comm.sendDoubles(fpc,epsc0,fpcu,epscu,getDbTagData(),CommMetaData(2));
    res+= comm.sendDoubles(rat,ft,Ets,hstvP.ecmin,hstvP.dept,getDbTagData(),CommMetaData(3));
    res+= comm.sendDoubles(hstvP.eps,hstvP.sig,hstvP.e,hstv.ecmin,hstv.dept,hstv.sig,getDbTagData(),CommMetaData(4));
    res+= comm.sendDoubles(hstv.e,hstv.eps,getDbTagData(),CommMetaData(5));
    return res;
  }

//! @brief Receives object members through the communicator argument.
int XC::Concrete02::recvData(const Communicator &comm)
  {
    int res= RawConcrete::recvData(comm);
    res+= comm.receiveDoubles(fpc,epsc0,fpcu,epscu,getDbTagData(),CommMetaData(2));
    res+= comm.receiveDoubles(rat,ft,Ets,hstvP.ecmin,hstvP.dept,getDbTagData(),CommMetaData(3));
    res+= comm.receiveDoubles(hstvP.eps,hstvP.sig,hstvP.e,hstv.ecmin,hstv.dept,hstv.sig,getDbTagData(),CommMetaData(4));
    res+= comm.receiveDoubles(hstv.e,hstv.eps,getDbTagData(),CommMetaData(5));
    return res;
  }
//! @brief Send the object through the given communicator.
int XC::Concrete02::sendSelf(Communicator &comm)
  {
    setDbTag(comm);
    const int dataTag= getDbTag();
    inicComm(6);
    int res= sendData(comm);

    res+= comm.sendIdData(getDbTagData(),dataTag);
    if(res < 0)
      std::cerr << getClassName() << "::" << __FUNCTION__
		<< "; failed to send data\n";
    return res;
  }
//! @brief Receive the object through the given communicator.
int XC::Concrete02::recvSelf(const Communicator &comm)
  {
    inicComm(6);
    const int dataTag= getDbTag();
    int res= comm.receiveIdData(getDbTagData(),dataTag);

    if(res<0)
      std::cerr << getClassName() << "::" << __FUNCTION__
		<< "; failed to receive ids.\n";
    else
      {
        //setTag(getDbTagDataPos(0));
        res+= recvData(comm);
        if(res<0)
          std::cerr << getClassName() << "::" << __FUNCTION__
		    << "; failed to receive data.\n";
      }
    return res;
  }

void XC::Concrete02::Print(std::ostream &s, int flag) const
  {
    hstv.Print(s);
  }

//! @brief Monotonic envelope of concrete in tension (positive envelope).
//! @param epsc[in]: concrete strain.
//! @param sigc[out]: concrete stress.
//! @param Ect[out]: tangent concrete modulus.
void XC::Concrete02::Tens_Envlp(double epsc, double &sigc, double &Ect)
  {
    /*-----------------------------------------------------------------------
    ! monotonic envelope of concrete in tension (positive envelope)
    !
    !   ft = concrete tensile strength
    !   Ec0= initial tangent modulus of concrete 
    !   Ets= tension softening modulus
    !   epsc= concrete strain
    !
    !   returned variables
    !    sigc= stress corresponding to hstv.eps
    !    Ect= tangent concrete modulus
    !-----------------------------------------------------------------------*/
    
    const double Ec0= this->getInitialTangent();

    const double eps0= ft/Ec0;
    const double epsu= ft*(1.0/Ets+1.0/Ec0);
    if(epsc<=eps0)
      {
        sigc= epsc*Ec0;
        Ect= Ec0;
      }
    else
      {
        if(epsc<=epsu)
	  {
            Ect= -Ets; // Softening: negative slope.
            sigc= ft-Ets*(epsc-eps0);
          }
	else
	  {
            // Ect= 0.0
            Ect= 1.0e-10;
            sigc= 0.0;
          }
      }
  }

  
void XC::Concrete02::Compr_Envlp(double epsc, double &sigc, double &Ect) 
  {
    /*-----------------------------------------------------------------------
    ! monotonic envelope of concrete in compression (negative envelope)
    !
    !   fpc= concrete compressive strength
    !   epsc0= strain at concrete compressive strength
    !   fpcu= stress at ultimate (crushing) strain 
    !   epscu= ultimate (crushing) strain
    !   Ec0= initial concrete tangent modulus
    !   epsc= strain
    !
    !   returned variables
    !   sigc= current stress
    !   Ect= tangent concrete modulus
    -----------------------------------------------------------------------*/

    const double Ec0= getInitialTangent();

    const double ratLocal= epsc/epsc0;
    if(epsc>=epsc0)
      {
        sigc= fpc*ratLocal*(2.0-ratLocal);
        Ect= Ec0*(1.0-ratLocal);
      }
    else
      {
        //   linear descending branch between epsc0 and epscu
        if(epsc>epscu)
	  {
            sigc= (fpcu-fpc)*(epsc-epsc0)/(epscu-epsc0)+fpc;
            Ect= (fpcu-fpc)/(epscu-epsc0);
          }
	else
	  {
            // flat friction branch for strains larger than epscu
            sigc= fpcu;
            Ect= 1.0e-10;
            //       Ect= 0.0
          }
      }
    return;
  }

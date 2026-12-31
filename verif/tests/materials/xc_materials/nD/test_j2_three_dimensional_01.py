# -*- coding: utf-8 -*-
''' Elastic response of the J2ThreeDimensional material. Home made test.

    Below the yield stress the material must follow Hooke's law:
    sigma_11= (K+4/3*G)*eps_11 and sigma_22= sigma_33= (K-2/3*G)*eps_11
    for the uniaxial strain eps_11.
'''

from __future__ import print_function
from __future__ import division

import xc

E= 200e9 # Young modulus (Pa)
nu= 0.3 # Poisson's ratio
fy= 235e6 # yield stress (Pa)
K= E/(3*(1-2*nu)) # bulk modulus
G= E/(2*(1+nu)) # shear modulus

# Define finite element problem.
feProblem= xc.FEProblem()
preprocessor=  feProblem.getPreprocessor

# Define material.
steel= preprocessor.getMaterialHandler.newMaterial("J2_three_dimensional", "steel")
steel.setup(K, G, fy, fy, 0.0, 0.0, 0.0)

# Uniaxial strain, below the yield stress.
eps= 1e-4
steel.setTrialStrain(xc.Vector([eps,0.0,0.0,0.0,0.0,0.0]))

c11= K+4/3.0*G
c12= K-2/3.0*G
refStress= xc.Vector([c11*eps,c12*eps,c12*eps,0.0,0.0,0.0])
ratio1= (steel.getStress()-refStress).Norm()/refStress.Norm()

refTangent= xc.Matrix([[c11,c12,c12,0,0,0],[c12,c11,c12,0,0,0],[c12,c12,c11,0,0,0],[0,0,0,G,0,0],[0,0,0,0,G,0],[0,0,0,0,0,G]])
ratio2= (steel.getTangent()-refTangent).Norm()/refTangent.Norm()
ratio3= (steel.getInitialTangent()-refTangent).Norm()/refTangent.Norm()

'''
print('ratio1= ', ratio1)
print('ratio2= ', ratio2)
print('ratio3= ', ratio3)
'''

import os
from misc_utils import log_messages as lmsg
fname= os.path.basename(__file__)
if (abs(ratio1)<1e-10) and (abs(ratio2)<1e-10) and (abs(ratio3)<1e-10):
    print('test '+fname+': ok.')
else:
    lmsg.error(fname+' ERROR.')

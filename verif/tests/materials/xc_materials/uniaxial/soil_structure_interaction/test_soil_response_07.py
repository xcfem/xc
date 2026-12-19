# -*- coding: utf-8 -*-
''' Pressure-displacement diagram verification test. Check equilibrium
when killing the element at the left side.'''

__author__= "Luis C. Pérez Tato (LCPT) and Ana Ortega (AO_O)"
__copyright__= "Copyright 2022, LCPT and AO_O"
__license__= "GPL"
__version__= "3.0"
__email__= "l.pereztato@ciccp.es ana.ortega@ciccp.es"

# Workaround to avoid MPI_Init to hang due to the problem explained
# here: https://bugs.launchpad.net/ubuntu/+source/hwloc/+bug/2162940?comments=all
import os
os.environ.setdefault("HWLOC_COMPONENTS", "-gl")
# End of the workaround.
import math
import xc
from geotechnics import earth_pressure
from materials import typical_materials
from model import predefined_spaces
from solution import predefined_solutions

phi= math.pi/6.0
rankineSoil= earth_pressure.RankineSoil(phi, rho= 2000, Kh= 30e6)

depth= 3.0 # 3 m
tributaryArea= 1.5 # 1.5 m2

sg_v= rankineSoil.getVerticalStressAtDepth(z= depth)
samplePoints, initStrain= earth_pressure.get_horizontal_soil_reaction_diagram(sg_v= sg_v, tributaryArea= tributaryArea, Ka= rankineSoil.Ka(), K0= rankineSoil.K0Jaky(), Kp= rankineSoil.Kp(), Kh= rankineSoil.Kh)

# Model definition
feProblem= xc.FEProblem()
preprocessor=  feProblem.getPreprocessor
## Nonlinear spring material
nlSpringMaterial= typical_materials.defHorizontalSoilReactionMaterial(preprocessor, name= "soilResponse", samplePoints= samplePoints, initStrain= -initStrain, noTension= True)

# Spring opposed to soil movement to simulate the earth-retaining structure.
k= typical_materials.defElasticMaterial(preprocessor, "k",E= 1e6)
maxForce= samplePoints[-1][1]
xMax= maxForce/k.E

## Problem type
nodes= preprocessor.getNodeHandler
modelSpace= predefined_spaces.StructuralMechanics2D(nodes)

## Define mesh.
n1= nodes.newNodeXY(0,0)
n2= nodes.newNodeXY(0,0)

## Constraints
modelSpace.fixNode000(n1.tag)
modelSpace.fixNodeF00(n2.tag)

## Define element.
elements= preprocessor.getElementHandler
elements.dimElem= 2 # Dimension of element space

### Left element.
elements.defaultMaterial= nlSpringMaterial.name
zlLeft= elements.newElement("ZeroLength",xc.ID([n1.tag, n2.tag]))
soilMaterialLeft= zlLeft.getMaterials()[0]
zlLeft.setupVectors(xc.Vector([-1,0,0]),xc.Vector([0,-1,0]))

### Right element.
elements.defaultMaterial= nlSpringMaterial.name
zlRight= elements.newElement("ZeroLength",xc.ID([n1.tag,n2.tag]))
soilMaterialRight= zlRight.getMaterials()[0]
zlRight.setupVectors(xc.Vector([1,0,0]),xc.Vector([0,1,0]))


### "earth retaining structure" spring.
elements.defaultMaterial= k.name
spring= elements.newElement("ZeroLength",xc.ID([n1.tag,n2.tag]))
spring.setupVectors(xc.Vector([1,0,0]),xc.Vector([0,1,0]))

# Solve 
solProc= predefined_solutions.PenaltyKrylovNewton(prb= feProblem, maxNumIter= 10, numSteps= 10, convergenceTestTol= 1e-4, printFlag= 0)
ok= solProc.solve()
if(ok!=0):
    lmsg.error('Can\'t solve')
    exit(1)

dispXN2= n2.getDisp[0]
ratio0= dispXN2

rightMaterialStrain= soilMaterialRight.getStrain()
rightMaterialStress= soilMaterialRight.getStress()
leftMaterialStrain= soilMaterialLeft.getStrain()
leftMaterialStress= soilMaterialLeft.getStress()

ratio1= abs(rightMaterialStress+44129.924999999996)/44129.924999999996
ratio2= abs(leftMaterialStress+44129.924999999996)/44129.924999999996

# Kill left element.
toKill= preprocessor.getSets.defSet('kill')
toKill.elements.append(zlLeft)
toKill.killElements()
# tangentStiffness= zlLeft.getTangentStiff()
# print('tangentStiffness= ', tangentStiffness)
# tangentStiffness= zlRight.getTangentStiff()
# print(tangentStiffness)
# quit()
# kk= typical_materials.defElasticMaterial(preprocessor, "kk",E= 1e8)
# zlLeft.setMaterial(0, kk.name)

# Solve again
ok= solProc.solve()
if(ok!=0):
    lmsg.error('Can\'t solve')
    exit(1)

dispXN2B= n2.getDisp[0]
NRight= zlRight.getResistingForce()[0]
rightMaterialStrainB= soilMaterialRight.getStrain()
rightMaterialStressB= soilMaterialRight.getStress()
NLeft= zlLeft.getResistingForce()[0]
leftMaterialStrainB= soilMaterialLeft.getStrain()
leftMaterialStressB= soilMaterialLeft.getStress()
NSpring= spring.getResistingForce()[0]

ratio3= abs(NLeft)/abs(NRight) # NLeft almost zero.
ratio4= abs(NSpring+NRight)/abs(NSpring)


'''
print('\nright material strain: ', rightMaterialStrain)
print('right material stress: ', rightMaterialStress)
print('dispXN2= ', dispXN2)
print('left material strain: ', leftMaterialStrain)
print('left material stress: ', leftMaterialStress)
print('dispXN2B= ', dispXN2B)
print('NRight= ', NRight/1e3, 'kN')
print('right material strain: ', rightMaterialStrainB)
print('right material stress: ', rightMaterialStressB)
print('NLeft= ', NLeft/1e3, 'kN')
print('left material strain: ', leftMaterialStrainB)
print('left material stress: ', leftMaterialStressB)
print('ratio3= ', ratio3)
print('NSpring= ', NSpring/1e3, ' kN')
print('ratio4= ', ratio4)
'''

import os
from misc_utils import log_messages as lmsg
fname= os.path.basename(__file__)
if((abs(ratio0)<1e-12) and (abs(ratio1)<1e-4) and (abs(ratio2)<1e-4) and (abs(ratio3)<1e-5) and (abs(ratio4)<1e-5)):
    print('test '+fname+': ok.')
else:
    lmsg.error(fname+' ERROR.')





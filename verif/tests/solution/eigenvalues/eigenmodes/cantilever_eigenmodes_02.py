# -*- coding: utf-8 -*-
''' Taken from the example A47 of the del SOLVIA Verification Manual.'''

import xc
from model import predefined_spaces
from solution import predefined_solutions
from materials import typical_materials
import math

__author__= "Luis C. Pérez Tato (LCPT)"
__copyright__= "Copyright 2014, LCPT"
__license__= "GPL"
__version__= "3.0"
__email__= "l.pereztato@gmail.com"

L= 1 # Cantilever length in meters
b= 0.05 # Cross section width in meters
h= 0.10 # Cross section depth in meters
A= b*h # Cross section area en m2
I= 1/12.0*b*h**3 # Moment of inertia in m4
J= 10*I # Cross section torsion constant
theta= math.radians(30)
E= 2.0E11 # Elastic modulus N/m2
nu= 0.3 # Poisson's ratio
G= E/(2*(1+nu)) # Shear modulus
dens= 7800 # Steel density kg/m3
m= A*dens # linear density.

NumDiv= 10
# Problem type
feProblem= xc.FEProblem()
preprocessor=  feProblem.getPreprocessor
nodes= preprocessor.getNodeHandler

modelSpace= predefined_spaces.StructuralMechanics3D(nodes)
# Define materials
scc= typical_materials.defElasticSection3d(preprocessor, "scc",A,E,G,I,I,J)




# Geometric transformation(s)
lin= modelSpace.newLinearCrdTransf("lin",xc.Vector([0,0,1]))
# Seed element definition
modelSpace.setDefaultMaterial(scc)
modelSpace.setDefaultCoordTransf(lin)
beam3d= modelSpace.newSeedElement("ElasticBeam3d")
beam3d.rho= m # linear density.

# Problem geometry.
pt1= modelSpace.newKPoint(0.0,0.0,0.0)
pt2= modelSpace.newKPoint(L*math.cos(theta),L*math.sin(theta),0.0)
l= modelSpace.newLine(pt1,pt2)
l.nDiv= NumDiv

# Generate mesh.
setTotal= preprocessor.getSets.getSet("total")
setTotal.genMesh(xc.meshDir.I)

tagN1= pt1.getNode().tag
tagN2= pt2.getNode().tag

# Constraints
modelSpace.fixNode('000_000', tagN1)

# Solution procedure
analysis= predefined_solutions.frequency_analysis(feProblem)
analOk= analysis.analyze(1)

eig1= analysis.getEigenvalue(1)
omega= eig1**0.5
T= 2*math.pi/omega
fcalc= 1/T

lambdA= 1.87510407
fteor= lambdA**2/(2*math.pi*L**2)*math.sqrt(E*I/m)
ratio1= abs(fcalc-fteor)/fteor

''' 
print("omega= ",(omega))
print("T= ",(T))
print("fcalc= ",(fcalc))
print("fteor= ",(fteor))
print("ratio1= ",(ratio1))
'''

import os
from misc_utils import log_messages as lmsg
fname= os.path.basename(__file__)
if (abs(ratio1)<5e-3):
    print('test '+fname+': ok.')
else:
    lmsg.error(fname+' ERROR.')

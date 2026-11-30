# -*- coding: utf-8 -*-
''' Same as the example A47 of the SOLVIA Verification Manual but using
    concentrated nodal masses. 2D elastic beam element.'''

__author__= "Luis C. Pérez Tato (LCPT)"
__copyright__= "Copyright 2014, LCPT"
__license__= "GPL"
__version__= "3.0"
__email__= "l.pereztato@gmail.com"

import xc
from model import predefined_spaces
from model.sets import sets_mng 
from solution import predefined_solutions
from materials import typical_materials
import math

L= 1 # Cantilever length in meters
b= 0.05 # Cross section width in meters
h= 0.10 # Cross section depth in meters
A= b*h # Cross section area en m2
I= 1/12.0*b*h**3 # Moment of inertia in m4
theta= math.radians(30)
E= 2.0E11 # Elastic modulus in N/m2
dens= 7800 # Steel density in kg/m3
m= A*dens # linear density.

NumDiv= 10
# Problem type
feProblem= xc.FEProblem()
preprocessor= feProblem.getPreprocessor
nodes= preprocessor.getNodeHandler
modelSpace= predefined_spaces.StructuralMechanics2D(nodes)

# Define materials
scc= typical_materials.defElasticSection2d(preprocessor, "scc",A,E,I)

# Geometric transformation(s)
lin= modelSpace.newLinearCrdTransf("lin")

# Seed element definition
modelSpace.setDefaultMaterial(scc)
modelSpace.setDefaultCoordTransf(lin)
beam2d= modelSpace.newSeedElement("ElasticBeam2d")
beam2d.h= h
beam2d.rho= 0.0 # zero mass elements.

pt1= modelSpace.newKPoint(0.0,0.0,0.0)
pt2= modelSpace.newKPoint(L*math.cos(theta),L*math.sin(theta),0.0)
l= modelSpace.newLine(pt1,pt2)
l.nDiv= NumDiv

# Generate mesh.
setTotal= preprocessor.getSets.getSet("total")
setTotal.genMesh(xc.meshDir.I)

# Constraints
constrainedNodeTag= pt1.getNode().tag
modelSpace.fixNode('000', constrainedNodeTag)

# Assign mass to nodes.
tributaryLengths= sets_mng.get_tributary_areas(xcSet= setTotal, initialGeometry= True)
templateMassMatrix= xc.Matrix([[1,0,0],
                               [0,1,0],
                               [0,0,1e-10]]) # 1e-6: avoid singularities.
totalMass= 0.0
for n in setTotal.nodes:
    tributaryLength= tributaryLengths[n.tag]
    tributaryMass= tributaryLength*dens*A
    massMatrix= tributaryMass*templateMassMatrix
    n.setMassMatrix(massMatrix)
    totalMass+= tributaryMass
refMass= dens*A*L
massErr= abs(totalMass-refMass)/refMass

# Solution procedure
analysis= predefined_solutions.frequency_analysis(feProblem)
analOk= analysis.analyze(1)

# Compute results
eig1= analysis.getEigenvalue(1)
omega= eig1**0.5 # natural frequency
T= 2*math.pi/omega # period
fcalc= 1/T # frequency


lambdaA= 1.87510407
fteor= lambdaA**2/(2*math.pi*L**2)*math.sqrt(E*I/m)
ratio1= abs(fcalc-fteor)/fteor

''' 
print('totalMass= ', totalMass)
print('refMass= ', refMass)
print('massErr= ', massErr)
print("omega= ",(omega))
print("T= ",(T))
print("fcalc= ",(fcalc))
print("fteor= ",(fteor))
print("ratio1= ",(ratio1))
'''

import os
from misc_utils import log_messages as lmsg
fname= os.path.basename(__file__)
if (massErr<1e-12) and (abs(ratio1)<5e-3):
    print('test '+fname+': ok.')
else:
    lmsg.error(fname+' ERROR.')

# from postprocess import output_handler
# #########################################################
# # Graphic stuff.
# oh= output_handler.OutputHandler(modelSpace)

# ## Uncomment to display the eigenvectors
# oh.displayEigenvectors()

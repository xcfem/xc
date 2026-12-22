# -*- coding: utf-8 -*-
'''Beam under movable load.'''

from __future__ import print_function
from __future__ import division

__author__= "Luis C. Pérez Tato (LCPT) and Ana Ortega (AOO)"
__copyright__= "Copyright 2021, LCPT and AOO"
__license__= "GPL"
__version__= "3.0"
__email__= "l.pereztato@gmail.com"

import math
import geom
import xc
from solution import transient
from model import predefined_spaces
from materials.ec3 import EC3_materials # Steel shapes.
from misc_utils import log_messages as lmsg
from actions import loads

# Problem type
feProblem= xc.FEProblem()
preprocessor=  feProblem.getPreprocessor   
nodes= preprocessor.getNodeHandler
modelSpace= predefined_spaces.StructuralMechanics2D(nodes)

# Problem geometry
span= 12
pt1= modelSpace.newKPoint(0,0)
pt2= modelSpace.newKPoint(span,0)

ln= modelSpace.newLine(pt1, pt2)
ln.nDiv= 10

# Material
steelType= EC3_materials.S235JR # steel type
shape= EC3_materials.IPEShape(steel= steelType, name= 'IPE_200')
scc= shape.defElasticShearSection2d(preprocessor, "scc")
linearRho= shape.getRho()
E= shape.steelType.E
I= shape.Iz()

# Mesh generation

## Geometric transformations
lin= modelSpace.newLinearCrdTransf("lin")

## Seed element
seedElemHandler= preprocessor.getElementHandler.seedElemHandler
seedElemHandler.dimElem= 2 # Bars defined in a three dimensional space.
seedElemHandler.defaultMaterial= scc.name
seedElemHandler.defaultTransformation= lin.name
beam2d= seedElemHandler.newElement("ElasticBeam2d")

ln.genMesh(xc.meshDir.I)

nA= pt1.getNode()
nC= ln.getNearestNode(geom.Pos3d(span/2,0.0,0.0))
nB= pt2.getNode()

# Constraints
modelSpace.fixNode00F(nA.tag)
modelSpace.fixNodeF0F(nB.tag)

## Load definition.
### Load value.
F= 700
v= 2.25*0.8 # load speed.
tIni= 0.0
tFin= span/v
incT= (tFin-tIni)/100 # time step.
### Compute node list.
nodeList= list()
nodeTagList= list()
for n in ln.nodes:
    nodeList.append((n.tag, n.getInitialPos3d.x))
    nodeTagList.append(n.tag)
nodeList.sort(key=lambda tup: tup[1])  # sorts in place
movableLoad= loads.MovableLoad(P= F, v= v, t0= tIni, nodes= nodeList)
ti, loadHistory= movableLoad.getNodeLoadHistory(tBegin= tIni, tEnd= tFin, step= incT)
dT= ti[1]-ti[0]
assert(dT==incT)
#### Create time series and load pattern.
loadHandler= preprocessor.getLoadHandler
lPatterns= loadHandler.getLoadPatterns
timeSeries= dict()
loadPatterns= dict()
for nTag in loadHistory:
    tsName= 'ts'+str(nTag)
    tmp= lPatterns.newTimeSeries("path_ts",tsName)
    lh= loadHistory[nTag] # load history for the node.
    tmp.path= xc.Vector(lh)
    tmp.setTimeIncr(dT)
    timeSeries[nTag]= tmp
    lPatterns.currentTimeSeries= tsName
    lpName= 'lp'+str(nTag)
    lp= lPatterns.newLoadPattern("default",lpName)
    lp.newNodalLoad(nTag, xc.Vector([0,-1,0]))
    loadPatterns[lpName]= lp
    
### Add load cases to domain.
for lpName in loadPatterns:
    modelSpace.addLoadCaseToDomain(lpName)
    
# Define RECORDERS
cDisp= list()
recDisp= preprocessor.getDomain.newRecorder("node_prop_recorder",None)
recDisp.setNodes(xc.ID([nC.tag]))
recDisp.callbackRecord= "cDisp.append([self.getDomain.getTimeTracker.getCurrentTime,self.getDisp])"
cAccel= list()
recAccel= preprocessor.getDomain.newRecorder("node_prop_recorder",None)
recAccel.setNodes(xc.ID(nodeTagList))
recAccel.callbackRecord= "cAccel.append([self.tag,self.getDomain.getTimeTracker.getCurrentTime,self.getAccel])"

### Dynamic analysis.
preprocessor.getDomain.setTime(0.0) # initialize time.
duration= ti[-1]-ti[0]
numberOfSteps= int(duration/dT)

solProc= transient.PlainLinearNewmark(feProblem, numSteps= numberOfSteps, timeStep= dT)
if(solProc.solve()!=0):
    lmsg.error('Dynamic analysis failed.')
    quit()

# Extract results.
ti= list()
Dzi= list()
for r in cDisp:
    ti.append(r[0])
    Dzi.append(r[1][1])

print(Dzi)
refDzi= [-8.657507301623927e-05, -0.00036127213943189425, -0.0006462019152759127, -0.0007423055097204131, -0.0008202951066265272, -0.0010839924155890215, -0.0013777958492030352, -0.0014847316577574965, -0.0015547580853261763, -0.0018071419982512039, -0.002102695924139499, -0.0021981867102933888, -0.0022358705852556678, -0.0024707222090174772, -0.002772336034731946, -0.002882297629917851, -0.0029127163388288, -0.0031344590643459006, -0.003441240161887715, -0.0035656222657602897, -0.0035792783347214554, -0.003739985501031803, -0.004002515782644507, -0.0041278368186335665, -0.004139979340294998, -0.004287377790018008, -0.004551771133250234, -0.0046890614490706145, -0.004701718616942915, -0.004835166143376676, -0.005080758975708299, -0.005161982723505662, -0.005105823075797465, -0.005203553071179441, -0.005450412221203463, -0.005546874997959772, -0.005490670529130756, -0.005573121804152065, -0.00581887254466786, -0.005931324596033495, -0.005845808207188545, -0.005826660715608067, -0.005979617691467966, -0.0060747163967124216, -0.005994426421125825, -0.005963966231376366, -0.006109962381719476, -0.006217094469906058, -0.006143438031726581, -0.006102043548170298, -0.0062011067548906895, -0.006219838796255774, -0.006052821898243155, -0.005957748744314315, -0.006051944864430754, -0.006083072458996436, -0.0059233830963715695, -0.005814562394280667, -0.005902265273131512, -0.0059455411223952, -0.005763787680082813, -0.0055555986632701585, -0.005545177387042777, -0.0055670597171727145, -0.005396853481203228, -0.005180916103350927, -0.005157759167276717, -0.005187899804110888, -0.00502938694499807, -0.004807476565281713, -0.004750780259936195, -0.004720153404405647, -0.004503443683723095, -0.004254582810126237, -0.004185997254406277, -0.004163455451054491, -0.003958026304555165, -0.003702186142200797, -0.003621951707013862, -0.0036052895029725527, -0.0034010821503874544, -0.0030920974163912754, -0.0029514763700964146, -0.0029257940557153995, -0.0027366748121994177, -0.002424538338584845, -0.002269984500657646, -0.0022454013112600947, -0.0020715659046283527, -0.001757931247177666, -0.0015835954384445879, -0.0015353941997029044, -0.0013513649674691517, -0.0010323502123460527, -0.0008435504160483512, -0.0007958154504667349, -0.0006248924895590712, -0.00030752290611114343, -0.00010427477259686096, -5.549029422269123e-05]

error= 0.0
for expected, computed in zip(refDzi, Dzi):
    error+= (expected-computed)**2
error= math.sqrt(error)

# Get peak acceleration.
peakAccel= 0.0
tagNodePeakAccel= -1
timePeakAccel= -1.0
xNodePeakAccel= -1.0
for row in cAccel:
    tag= row[0]
    t= row[1]
    accel= row[2][1]
    x= preprocessor.getDomain.getMesh.getNode(tag).getInitialPos3d.x
    if(accel>peakAccel):
        peakAccel= accel
        tagNodePeakAccel= tag
        timePeakAccel= t
        xNodePeakAccel= x
        
''' 
print('span: ', span, 'm')
print('peak acceleration in node: ', tagNodePeakAccel, '(x= ', xNodePeakAccel, ') at time: ', timePeakAccel, ' s with value a_peak= ', peakAccel, 'm/s2')
print("error= ",error)
'''

import os
from misc_utils import log_messages as lmsg
fname= os.path.basename(__file__)
if abs(error)<1e-12:
    print('test '+fname+': ok.')
else:
    lmsg.error(fname+' ERROR.')

# # Display results
# import matplotlib.pyplot as plt
# plt.plot(ti, Dzi)
# plt.show()

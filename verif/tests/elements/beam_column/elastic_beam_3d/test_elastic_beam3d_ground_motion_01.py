# -*- coding: utf-8 -*-
''' Check response to ground-motion inertia load of the elastic beams with 
element mass.

Under UniformExcitation, addInertiaLoadToUnbalance stores the inertia load
-M*R*ag in the element load vector. getResistingForce() subtracts it when
rho != 0, and getResistingForceIncInertia() calls getResistingForce(), so the
load vector must not be subtracted a second time there. ElasticBeam3d is the
control: it always subtracted the load once.

Reference values (ag = 2.0, rho = 0.8 per unit length):
  rigid-body probe  a beam free only in the excitation direction has no
                    stiffness in rigid translation, so every node's relative
                    acceleration is exactly -ag = -2.0 (double count: -4.0).
  base reaction     all nodes fixed in the excitation direction, lumped mass:
                    the dynamic reactions in that direction sum to
                    rho*L*ag = 0.8*3.0*2.0 = 4.8 (double count: 9.6).
  differential      a cantilever with element -mass (lumped) reproduces, step
                    for step, the same cantilever carrying the identical lumped
                    masses as nodal masses (double count: exactly 2x).

Based on the test: 
https://github.com/OpenSees/OpenSees/blob/master/tests/test_elastic_beam_ground_motion.py
'''

__author__= "Luis C. Pérez Tato (LCPT) and Ana Ortega (AOO)"
__copyright__= "Copyright 2026, LCPT and AOO"
__license__= "GPL"
__version__= "3.0"
__email__= "l.pereztato@gmail.com"

import math
import xc
from solution import predefined_solutions
from model import predefined_spaces
from model.sets import sets_mng 
from materials import typical_materials
from misc_utils import log_messages as lmsg
from solution import transient

def create_nodes(modelSpace, nel, length):
    ''' Create the nodes.

    :param modelSpace: wrapper of the FE problem preprocessor.
    :param nel: number of elements.
    :param length: total length of the cantilever.
    '''
    retval= list()
    h = length / nel # element length.
    for k in range(nel + 1):
        newNode= modelSpace.newNode(k*h, 0.0, 0.0)
        retval.append(newNode)
    return retval

def create_section(modelSpace, A, E, G, Iy, Iz, J, rho):
    ''' Create the section material.

    :param modelSpace: wrapper of the FE problem preprocessor.
    :param A: cross-section area.
    :param E: elastic modulus.
    :param G: elastic shear modulus.
    :param Iy: moment of inertia around y axis.
    :param Iz: moment of inertia around z axis.
    :param J: torsional moment of inertia.
    :param rho: linear density.
    '''
    sectionProperties= xc.CrossSectionProperties3d()
    sectionProperties.A= A; sectionProperties.E= E; sectionProperties.G= G
    sectionProperties.Iy= Iy; sectionProperties.Iz= Iz; sectionProperties.J= J
    sectionProperties.rho= rho # Material density
    preprocessor= modelSpace.preprocessor
    return typical_materials.defElasticSectionFromMechProp3d(preprocessor, "section", sectionProperties)


def create_element(modelSpace, iNode, jNode, section, crdTransf, cmass=False):
    ''' Create an ElasticBeam3d element between the given nodes.

    :param modelSpace: wrapper of the FE problem preprocessor.
    :param iNode: i node for the new element.
    :param jNode: j node for the new element.
    :param section: section material for the new element.
    :param crdTransf: coordinate transformation for the new element.
    :param cmass: if true, use consistent mass matrix (instead of a lumped one).
    '''
    # Material.
    modelSpace.setDefaultMaterial(section)
    # Coordinate transformation.
    modelSpace.setDefaultCoordTransf(crdTransf)
    retval= modelSpace.newElement("ElasticBeam3d", [iNode.tag, jNode.tag])
    if(cmass):
        lmsg.error('cmass parameter not implemented yet.')
    return retval

def create_ground_motion_y(modelSpace, factor):
    ''' Create the ground motion on y axis.

    :param modelSpace: wrapper of the FE problem preprocessor.
    :param factor: the load factor to apply.
    '''
    # Constant time series.
    newTimeSeries= modelSpace.newTimeSeries(name= 'y_gm_ts', tsType= 'constant_ts', setCurrent= True)
    # Uniform excitation.
    gm= modelSpace.newLoadPattern(name= 'gm', lpType= 'uniform_excitation', setCurrent= True)
    gm.dof= 1 # acceleration along the y axis.
    motionRecord= gm.motionRecord
    hist= motionRecord.history
    hist.accel= newTimeSeries
    hist.accel.setFactor(factor)
    modelSpace.addLoadCaseToDomain(gm.name)
    
def create_cantilever(element_mass, nel, length, rho, cmass):
    ''' Create a cantilever using ElasticBeam3d elements.

    :param element_mass: if true use element masses to compute inertia,
                         otherwise use the nodal masses.
    :param nel: number of elements along the cantilever.
    :param length: total length of the cantilever.
    :param rho: linear density.
    :param cmass: if true, use consistent mass matrix (instead of a lumped one).
    '''
    # Define FE Problem.
    feProblem= xc.FEProblem()
    preprocessor=  feProblem.getPreprocessor
    nodeHandler= preprocessor.getNodeHandler
    modelSpace= predefined_spaces.StructuralMechanics3D(nodeHandler)
    
    # Create nodes.
    nodes= create_nodes(modelSpace, nel, length)
    h = length / nel
    # Create constraints.
    nodeToFix= nodes[0]
    modelSpace.fixNode('000_000', nodeToFix.tag)
    # Create material.
    if(element_mass):
        section= create_section(modelSpace, A= A, E= E, G= G, Iy= I, Iz= I, J= J, rho= rho)
    else:
        section= create_section(modelSpace, A= A, E= E, G= G, Iy= I, Iz= I, J= J, rho= 0.0)
    # Create coordinate transformation.
    lin= modelSpace.newLinearCrdTransf("lin", xc.Vector([0,1,0]))    
    # Create elements:
    n0= nodes[0]
    elements= list()
    for n1 in nodes[1:]:
        beamElem= create_element(modelSpace, iNode= n0, jNode= n1, section= section, crdTransf= lin, cmass= cmass)
        elements.append(beamElem)
        n0= n1
    cantileverSet= modelSpace.defSet('cantileverSet', elements= elements)
    cantileverSet.fillDownwards()
    totalMass= 0.0
    if(element_mass):
        for e in elements:
            massMatrix= e.mass
            totalMass+= massMatrix(0,0)+massMatrix(6,6)
    else:
        totalMass= 0.0
        tributaryLengths= sets_mng.get_tributary_areas(xcSet= cantileverSet, initialGeometry= True)
        templateMassMatrix= xc.Matrix([[1,0,0,0,0,0],
                                       [0,1,0,0,0,0],
                                       [0,0,1,0,0,0],
                                       [0,0,0,1e-10,0,0],
                                       [0,0,0,0,1e-10,0],
                                       [0,0,0,0,0,1e-10]]) # 1e-10: avoid singularities.
        for n in nodes:
            tributaryLength= tributaryLengths[n.tag]
            tributaryMass= tributaryLength*rho*A
            massMatrix= tributaryMass*templateMassMatrix
            n.setMassMatrix(massMatrix)
            totalMass+= tributaryMass
    # Compute first eigenvalue.
    analysis= predefined_solutions.frequency_analysis(feProblem)
    analOk= analysis.analyze(1)
    w1= math.sqrt(analysis.getEigenvalue(1))
    # ## Check first eigenvalue.
    lambdaA= 1.87510407
    fteor= lambdaA**2/(2*math.pi*length**2)*math.sqrt(E*I/(rho*A))
    Tteor= 1/fteor
    w1_teor= 2*math.pi/Tteor
    w1_err= abs(w1-w1_teor)/w1_teor

    create_ground_motion_y(modelSpace, factor= AG)
    # Solve transient problem.
    topNode= nodes[-1]
    nstep = 100
    dt = 1.5 * (2.0 * math.pi / w1_teor) / nstep
    # convTestType= 'norm_disp_incr_conv_test'
    convTestType= 'norm_unbalance_conv_test'
    transientSolProc= transient.PlainNewmarkNewtonRaphson(prb= feProblem, numSteps= 1, timeStep= dt, maxNumIter= 2, convTestType= convTestType, printFlag= 0)
    transientSolProc.setup()
    transientAnalysis= transientSolProc.getAnalysis()
    displacements= list()
    element0= elements[0]
    for i in range(nstep):
        result= transientAnalysis.analyze(1, .01)
        assert (result==0)
        yDisp= topNode.getDisp[1]
        time= modelSpace.getCurrentTime()
        displacements.append(yDisp)
    feProblem.clearAll()
    return displacements, totalMass, w1_err

lBeam= 3.0 # Length of the cantilever.
numberOfElements= 4 # Number of elements along the cantilever.
AG, E, G, A, I, J= 2.0, 2.0e5, 8.0e4, 0.02, 1.5e-4, 3.0e-4
beamMass= 2.4
RHO= beamMass/A/lBeam

elem, elemMass, w1_err_elem = create_cantilever(element_mass=True, nel= numberOfElements, length= lBeam, rho= RHO, cmass= False)
nodal, nodeMass, w1_err_nodal= create_cantilever(element_mass=False, nel= numberOfElements, length= lBeam, rho= RHO, cmass= False)
# Check masses.
massErr= max(abs(elemMass-beamMass)/beamMass, abs(nodeMass-beamMass)/beamMass)
testOK= (massErr<1e-12)
# Check eigenmodes.
testOK&= (w1_err_elem<.05) and (w1_err_nodal<.05)
# Check displacements.
scale = max(abs(u) for u in nodal)
assert scale > 0.0
worst= max(abs(a - b) for a, b in zip(elem, nodal))
tol= 1e-9 * scale
testOK&= worst<tol
# assert worst <= tol, (
#     f"element -mass departs from the same masses as nodal masses by "
#     f"{worst / scale:.3e} of peak")

'''
print('Reference mass: ', beamMass)
print('Mass computed from nodes: ', nodeMass) 
print('Mass computed from elements: ', elemMass) 
print('\nError computing first natural frequency from nodes: ', w1_err_nodal*1e2, '%')
print('Error computing first natural frequency from elements: ', w1_err_elem*1e2, '%')
print('\nMaximum displacement: ', scale)
print('Maximum difference in displacements: ', worst)
print('Tolerance for maximum difference in displacements: ', tol)
'''

import os
from misc_utils import log_messages as lmsg
fname= os.path.basename(__file__)
if testOK:
    print('test '+fname+': ok.')
else:
    lmsg.error(fname+' ERROR.')

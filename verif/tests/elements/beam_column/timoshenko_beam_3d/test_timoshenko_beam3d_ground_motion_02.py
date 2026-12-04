# -*- coding: utf-8 -*-
''' Check the internal forces computed by ElasticTimoshenkoBeam3d when solving 
    a transient problem with a UniformExcitation load pattern.

    Model: massless cantilever with a lumped mass at the free end -> SDOF.
    Constant ground acceleration a_g applied suddenly (undamped):

        m u'' + k u = -m a_g   =>   u(t) = -(m a_g/k) (1 - cos(w t)),  w= sqrt(k/m)

    Internal forces at the fixed end:
      axial case:      N = k u = -m a_g (1-cos wt),  k= E A/L
      transverse case: V = k u,  M = V L,            k= 3 E I/L^3
'''

__author__= "Luis C. Pérez Tato (LCPT) and Ana Ortega (AOO)"
__copyright__= "Copyright 2026, LCPT and AOO"
__license__= "GPL"
__version__= "3.0"
__email__= "l.pereztato@gmail.com"

import math
import xc
from model import predefined_spaces
from materials import typical_materials
from solution import transient

silent= True

# Data
E= 2.1e11 # Young modulus [Pa]
nu= 0.3 # Poisson coefficient
G= E/(2*(1+nu)) # Shear modulus [Pa]
A= 0.01 # Area [m2]
alphaS= 5.0/6.0 # shear area reduction factor.
I= 8.0e-5 # Moment of inertia [m4]
L= 3.0 # Length [m]
m= 5000.0 # Tip mass [kg]
aG= 2.0 # Constant ground acceleration [m/s2]
tol= 0.01 # Tolerance relative to the peak force (2*m*aG).

def runCase(direction):
    ''' Run the transient analysis.

    :param direction: 'axial' or 'transverse'.
    :return: (dt, list of (t, uTip, N, V, M)).
    '''
    feProblem= xc.FEProblem()
    preprocessor= feProblem.getPreprocessor
    nodes= preprocessor.getNodeHandler
    modelSpace= predefined_spaces.StructuralMechanics3D(nodes)
    n1= modelSpace.newNode(0,0,0)
    n2= modelSpace.newNode(L,0,0)

    # Mass only at the tip (in the direction of the excitation).
    if(direction=='axial'):
        dofExc= 0 # X
        k= E*A/L
        massMatrix= xc.Matrix([[m,0,0,0,0,0],
                               [0,0,0,0,0,0],
                               [0,0,0,0,0,0],
                               [0,0,0,0,0,0],
                               [0,0,0,0,0,0],
                               [0,0,0,0,0,0]]) 
        n2.setMassMatrix(xc.Matrix(massMatrix))
    else:
        dofExc= 1 # Y
        Av= alphaS*A
        k= 1.0/(L**3/(3.0*E*I) + L/(G*Av))
        massMatrix= xc.Matrix([[0,0,0,0,0,0],
                               [0,m,0,0,0,0],
                               [0,0,0,0,0,0],
                               [0,0,0,0,0,0],
                               [0,0,0,0,0,0],
                               [0,0,0,0,0,0]]) 
        n2.setMassMatrix(xc.Matrix(massMatrix))
    w= math.sqrt(k/m)
    T= 2.0*math.pi/w

    # Material, transformation, element (rho= 0 -> massless beam).
    scc= typical_materials.defElasticShearSection3d(preprocessor, "scc", A= A, E= E, G= G, Iz= I, Iy= I, J= I/10.0, alpha_y= alphaS, alpha_z= alphaS)
    modelSpace.setDefaultMaterial(scc)
    lin= modelSpace.newLinearCrdTransf("lin", xc.Vector([0,1,0]))
    modelSpace.setDefaultCoordTransf(lin)
    beam= modelSpace.newElement("ElasticTimoshenkoBeam3d", xc.ID([n1.tag, n2.tag]))
    # Constraints.
    modelSpace.fixNode('000_000', n1.tag)

    # Load pattern: constant acceleration.
    ## Constant time series.
    ts= modelSpace.newTimeSeries(name= 'ts', tsType= 'constant_ts', setCurrent= True)
    lPatterns= preprocessor.getLoadHandler.getLoadPatterns

    # Uniform excitation.
    ue= modelSpace.newLoadPattern(name= 'ue', lpType= 'uniform_excitation', setCurrent= True)
    lp= lPatterns.newLoadPattern("uniform_excitation","0") # CHECK: pattern type name.
    ue.setDof(dofExc) # acceleration along the dofExc axis.
    motionRecord= ue.motionRecord
    hist= motionRecord.history
    hist.accel= ts
    hist.accel.setFactor(aG)
    modelSpace.addLoadCaseToDomain(ue.name)

    # Time stepping.
    dt= T/200.0
    nSteps= 400 # two periods
    
    # Solution procedure: Newmark (beta=1/4, gamma=1/2), linear system.
    convTestType= 'norm_unbalance_conv_test'
    transientSolProc= transient.PlainNewmarkNewtonRaphson(prb= feProblem, numSteps= 1, timeStep= dt, maxNumIter= 2, convTestType= convTestType, printFlag= 0)
    transientSolProc.setup()
    transientAnalysis= transientSolProc.getAnalysis()
    
    # Compute results.
    results= []
    for i in range(nSteps+1):
        ok= transientAnalysis.analyze(1, dt)
        assert(ok==0)
        t= i*dt
        beam.getResistingForce()
        N= beam.getN1
        V= beam.getVz1
        M= beam.getMy1
        results.append((t, n2.getDisp[dofExc], N, V, M))
    return dt, k, w, results

def checkCase(direction):
    dt, k, w, results= runCase(direction)
    peak= 2.0*m*aG # Peak value of the force in the SDOF system.
    maxErr= 0.0
    for (t, u, N, V, M) in results:
        uRef= -(m*aG/k)*(1.0-math.cos(w*t))
        fRef= k*uRef # N (axial) or V (transverse)
        # Displacement (sign is unambiguous).
        assert(abs(u-uRef) <= tol*abs(2.0*m*aG/k))
        if(direction=='axial'):
            err= abs(N-fRef)
            assert(abs(V)<1e-6*peak and abs(M)<1e-6*peak*L)
        else:
            mRef= -fRef*L
            err= max(abs(V-fRef), abs(M-mRef)/L)
            assert(abs(N)<1e-6*peak)
        maxErr= max(maxErr, err)
    ratio= maxErr/peak
    if(not silent):
        print(direction, ': max. force error / peak force= ', ratio)
    return ratio

ratios= [checkCase('axial'), checkCase('transverse')]

import os
from misc_utils import log_messages as lmsg
fname= os.path.basename(__file__)
if(max(ratios)<tol):
    print('test '+fname+': ok.')
else:
    lmsg.error(fname+' ERROR.')

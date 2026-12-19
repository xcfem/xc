# -*- coding: utf-8 -*-
''' Class to store the values of the geotechnical parameters along the 
    shaft of a pile.

References:
- Gazetas, G., & Dobry, R. (1984). "Simple Radiation Damping Model for Piles 
  and Footings." Journal of Engineering Mechanics, ASCE, Vol. 110, No. 6, 
  pp. 937-956.

- Boulanger, R. W., Curras, C. J., Kutter, B. L., Wilson, D. W., & Abghari, 
  A. (1999). "Seismic soil-pile-structure interaction experiments and 
  analyses." Journal of Geotechnical and Geoenvironmental Engineering, ASCE, 
  125(9), 750-759.

- Novak, M. (1974). "Dynamic stiffness and damping of piles." 
  Canadian Geotechnical Journal, 11(4), 574-598.

- Novak, M., & Sheta, M. (1980). "Approximate approach to contact problems of 
  piles." Proceedings of the ASCE National Convention, Dynamic Response of 
  Pile Foundations: Analytical Aspects, 53-79.

- Novak, M., Nogami, T., & Aboul-Ella, F. (1978). "Dynamic soil reactions for 
  plane strain case." Journal of the Engineering Mechanics Division, ASCE, 
  104(4), 953-959.

- Lysmer, J., y Richart, F. E. (1966). "Dynamic Response of Footings to 
  Vertical Loading." Journal of the Soil Mechanics and Foundations Division
   (ASCE).  Vol. 92, No. 1, págs. 65-91. 

'''

__author__= "Luis C. Pérez Tato (LCPT) , Ana Ortega (AO_O) "
__copyright__= "Copyright 2026, LCPT, AO_O"
__license__= "GPL"
__version__= "3.0"
__email__= "l.pereztato@ciccp.es, ana.Ortega@ciccp.es"

import os
import sys
import json
import math
import numpy as np
from scipy.constants import g
from scipy import interpolate
from geotechnics.foundations import soil_layers
from geotechnics.foundations import pytzqz_functions as pytzqzf
from matplotlib import pyplot, transforms
from misc_utils import log_messages as lmsg

class SoilSampledData(soil_layers.SoilLayers):
    ''' Class to store the values of the geotechnical parameters along the
        depth of a pile.
    '''
    def __init__(self, code, pile_data= None, puSwitch= 1, kSwitch= 1, waterTableZ= -math.inf, waterDensity= 1e3, groundLevel= 0.0, clay_Cd= 0.3, sand_Cd= 0.3, suction= 0.0, rock_py50= 2.5e-3, rock_tz50= 0.5e-3):
        ''' Constructor.

        :param code: code for the geotechnical parameters.
        :param pile_data: dictionary containing the geotechnical data of the
                          piles.
        :param puSwitch: select pult definition method for p-y curves
                         API --> 1
                         Brinch Hansen --> 2
        :param kSwitch: select variation in coefficent of subgrade reaction 
                        with depth for p-y curves
                        API linear variation (default)   --> 1
                        modified API parabolic variation --> 2
        :param waterTableZ: global Z coordinate of the water table.
        :param waterDensity: density of the water.
        :param groundLevel: global Z coordinate of the ground level.
        :param clay_Cd: drag resistance coefficient for clays (defaults to 0.3).
        :param sand_Cd: drag resistance coefficient for clays (defaults to 1.0).
        :param suction: Uplift resistance is equal to suction*qult. 
                        Default = 0.0. The value of suction must be 0.0 to 0.1.
        :param rock_py50: horizontal displacement corresponding to one-half the ultimate 
                          soil resistance for rocks.
        :param rock_tz50: vertical displacement corresponding to one-half the ultimate 
                          skin friction resistance for rocks.
        '''
        super().__init__(waterTableZ= waterTableZ, groundLevel= groundLevel, waterDensity= waterDensity, clay_Cd= clay_Cd, sand_Cd= sand_Cd, suction= suction)
        self.code= code
        self.pileData= pile_data
        self.interpolationsDict= dict()
        self.puSwitch= puSwitch
        self.kSwitch= kSwitch
        self.rock_py50= rock_py50
        self.rock_tz50= rock_tz50
        
    def readFromFile(self, inputFileName):
        ''' Read the geotechnical data from the given file.

        :param inputFileName: name of the input file.
        '''
        with open(inputFileName, 'r') as f:
            self.pileData= json.load(f)

    def __str__(self):
        retval= ""        
        pile_parameters= self.pileData
        kh_data= self.pileData['kh_data']
        for key in kh_data:
            values= kh_data[key]
            retval+= str(pile_key)+', kh_data, '+str(key)+' values= '+str(values)+'\n'
        bearing_data= self.pileData['bearing_data']
        for key in bearing_data:
            values= bearing_data[key]
            retval+= str(pile_key)+', bearing_data, '+str(key)+' values= '+str(values)+'\n'
        return retval

    def _get_bearing_data(self):
        ''' Return the bearing data corresponding to the pile with the given
            code.
        '''
        return self.pileData['bearing_data']

    def _get_horizontal_stiffness_data(self):
        ''' Return the horizontal stiffness data corresponding to the pile with
            the given code.
        '''
        return self.pileData['kh_data']
    
    def _plot_property_along_pile_depth(self, propName, depths, values, unitSymbol, lengthUnitSymbol= 'm'):
        ''' Plot the values of a property along the pile depth.

        :param propName: property name.
        :param depths: depths along the pile depth.
        :param values: values of the property along the pile depth.
        :param unitSymbol: unit symbol of the property.
        :parma lengthUnitSymbol: lenght unit symbol.
        '''
        x= np.array(values)
        y= np.array([-d for d in depths])
        line = pyplot.plot(x, y)
        pyplot.title(self.code+' '+propName)
        pyplot.xlabel(propName+' ('+str(unitSymbol)+')')
        pyplot.ylabel('Depth ('+str(lengthUnitSymbol)+')')#, fontweight='bold')

        pyplot.show()

    def _bearing_property_exists(self, propName):
        ''' Return True if the property with the given name exits.

        :param propName: name of the property.
        '''
        bearingProperties= self.getBearingProperties()
        return (propName in bearingProperties)

    def _get_sampled_depths(self):
        ''' Return the depths of the sampled data.'''
        depths= None
        bearingProperties= self.getBearingProperties()
        bearingData= self._get_bearing_data()
        return bearingData['depthi']

    def _get_bearing_property_along_pile_depth(self, propName):
        ''' Return the values of the property with the given name along the
            pile depth.

        :param propName: name of the property.
        '''
        depths= None
        values= None
        bearingProperties= self.getBearingProperties()
        if(propName in bearingProperties):
            bearingData= self._get_bearing_data()
            depths= bearingData['depthi'] # depths along the pile.
            values= bearingData[propName] # internal friction angles along the pile.
        else:
            className= type(self).__name__
            methodName= sys._getframe(0).f_code.co_name
            warnMsg= '; property: '+str(propName)
            warnMsg+= ' is not available for pile: '+str(self.code)
            warnMsg+= '. Candidates are: '
            warnMsg+= str(bearingProperties)
            lmsg.warning(className+'.'+methodName+warnMsg)
            
        return depths, values

    def _get_staircase_property_interpolation(self, propName, depths, values):
        ''' Return a staircase shaped interpolation function for the given 
            property.

        :param propName: name of the property.
        :param depths: depths of the sampled values.
        :param values: sampled values.
        '''
        retval= None
        interpolationFunctionName= propName+'_interpolation'
        if(depths is not None):
            if(interpolationFunctionName in self.interpolationsDict):
                retval= self.interpolationsDict[interpolationFunctionName]
            else:
                bearingData= self._get_bearing_data()
                depths_size= len(depths)
                values_size= len(values)
                # Create a staircase shaped interpolation.
                if(depths_size==values_size):
                    if(depths_size==1):
                        z= depths[0]
                        value= values[0]
                        retval= interpolate.interp1d([0.0, z], [value, value], fill_value='extrapolate')
                    elif(depths_size==2):
                        z1= depths[0]
                        z2= depths[1]
                        value1= values[0]
                        value2= values[1]
                        retval= interpolate.interp1d([0.0, z1-1e-3,z1+1e-3,z2], [value1, value1,value2,value2], fill_value='extrapolate')
                    elif(depths_size>=3):
                        zi= [0.0]
                        for depth in depths[:-1]:
                            zi.append(depth-1e-3)
                            zi.append(depth+1e-3)
                        zi.append(depths[-1])
                        vi= list()
                        for v in values:
                            vi.append(v)
                            vi.append(v)
                        retval= interpolate.interp1d(zi, vi, fill_value='extrapolate')
                    else:
                        className= type(self).__name__
                        methodName= sys._getframe(0).f_code.co_name
                        errorMsg= '; too many values ('+str(depthi_size)+')'
                        lmsg.error(className+'.'+methodName+errorMsg)
                if(retval is not None):
                    self.interpolationsDict[interpolationFunctionName]= retval
                else:
                    className= type(self).__name__
                    methodName= sys._getframe(0).f_code.co_name
                    errorMsg= '; incompatible sizes: '+str(pierCode)+' '+str(depthi_size)+' '+str(khi_size)
                    lmsg.error(className+'.'+methodName+errorMsg)
                    sys.exit(-1)
        # else:
        #     className= type(self).__name__
        #     methodName= sys._getframe(0).f_code.co_name
        #     errMsg= "; not sampled data for soil property: '"
        #     errMsg+= propName+"'."
        #     lmsg.error(className+'.'+methodName+errMsg)
        #     sys.exit(-1)
        return retval
        
    def _get_linear_property_interpolation(self, propName, depths, values):
        ''' Return a linear interpolation function for the given property.

        :param propName: name of the property.
        :param depths: depths of the sampled values.
        :param values: sampled values.
        '''
        retval= None
        if(depths is not None):
            interpolationFunctionName= propName+'_interpolation'
            if(interpolationFunctionName in self.interpolationsDict):
                retval= self.interpolationsDict[interpolationFunctionName]
            else:
                depths_size= len(depths)
                values_size= len(values)
                if(depths_size==values_size):
                    retval= interpolate.interp1d(depths, values, fill_value='extrapolate')
                    self.interpolationsDict[interpolationFunctionName]= retval
                else:
                    className= type(self).__name__
                    methodName= sys._getframe(0).f_code.co_name
                    errorMsg= '; incompatible sizes: '+str(pierCode)+' '+str(depths_size)+' '+str(values_size)
                    lmsg.error(className+'.'+methodName+errorMsg)
                    exit(1)
        return retval
        
    def getPileCodes(self):
        ''' Return a list of the pile codes defined in the stored data.'''
        return list(self.pileData.keys())

    def getBearingProperties(self):
        ''' Return a list of the names of the bearing properties defined for
            the pile with the given code.
        '''
        bearingData= self._get_bearing_data()
        return list(bearingData.keys())

    def getInternalFrictionAngleAlongDepth(self):
        ''' Return the values of the internal friction angles along the pile
            depth.

        '''
        return self._get_bearing_property_along_pile_depth(propName= 'phii')

    def getInternalFrictionAngleAtDepth(self, depth):
        ''' Return the value of the internal friction angle at the given depth.

        :param depth: desired depth.
        '''
        retval= None
        bearingProperties= self.getBearingProperties()
        if('phii' in bearingProperties):
            depths, values= self.getInternalFrictionAngleAlongDepth()
            interpolation= self._get_linear_property_interpolation(propName= 'phi', depths= depths, values= values)
            retval= float(interpolation(depth))
        return retval
    
    def plotInternalFrictionAngleAlongDepth(self, degrees=True):
        ''' Plot the values of the internal friction angles along the pile
            depth.

        :param degrees: if True, transform the angles to degrees.
        '''
        depthi, phii= self.getInternalFrictionAngleAlongDepth()
        if(phii is not None):
            tmp= [math.degrees(phi) for phi in phii]
            self._plot_property_along_pile_depth(propName= '$\phi$', depths= depthi, values= tmp, unitSymbol= 'º')

    def getCohesionAlongDepth(self):
        ''' Return the values of the soil cohesion along the pile depth.
        '''
        return self._get_bearing_property_along_pile_depth(propName= 'ci')

    def getCohesionAtDepth(self, depth):
        ''' Return the value of the cohesion at the given depth.

        :param depth: desired depth.
        '''
        retval= None
        bearingProperties= self.getBearingProperties()
        if('ci' in bearingProperties):
            depths, values= self.getCohesionAlongDepth()
            interpolation= self._get_linear_property_interpolation(propName= 'ci', depths= depths, values= values)
            retval= float(interpolation(depth))
        return retval
    
    def plotCohesionAlongDepth(self, unitConvFactor= 1e-3, unitSymbol= 'kPa'):
        ''' Plot the values of the soil cohesion along the pile depth.

        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, ci= self.getCohesionAlongDepth()
        if(ci is not None):
            tmp= [c*unitConvFactor for c in ci]
            self._plot_property_along_pile_depth(propName= 'c', depths= depthi, values= tmp, unitSymbol= unitSymbol)

    def getSoilTypeAtDepth(self, depth):
        ''' Return the soil type corresponding to the given depth.

        -soilType= 1 Backbone of p-y curve approximates Matlock (1970) soft 
                   clay relation.

        -soilType= 2 Backbone of p-y curve approximates API (1993) 
                   sand relation.

        :param depth: depth of the desired soil.
        '''
        retval= None
        soilPhi= self.getInternalFrictionAngleAtDepth(depth)
        if(soilPhi is not None): # it's a soil.
            c= self.getCohesionAtDepth(depth)
            if(c>0.0):
                retval= 1 # clay.
            else:
                phi_degrees= math.degrees(soilPhi)
                if(phi_degrees>pytzqzf._api_1987_internal_friction_angle_values_[0]):
                    retval= 2  # sand.
                else:
                    className= type(self).__name__
                    methodName= sys._getframe(0).f_code.co_name
                    warnMsg= '; internal friction angle: '+str(phi_degrees)
                    warnMsg+= ' too small for soil type 2'
                    warnMsg+= '. Returning soil type 1.'
                    lmsg.warning(className+'.'+methodName+warnMsg)
                    retval= 1 # clay.
        else: # it's a rock.
            retval= 1 # assimilated to clay. 
        return retval

    def getDragResistanceCoefficientAtDepth(self, depth):
        ''' Return the coefficient to compute the drag resistance within a 
            fully-mobilized gap as Cd*pult.

        :param depth: desired depth.
        '''
        soilType= self.getSoilTypeAtDepth(depth)
        if(soilType==1): # clay
            retval= self.clay_Cd
        else:
            retval= self.sand_Cd
        return retval
    
    def getUnitWeightAlongDepth(self):
        ''' Return the values of the soil unit weight along the pile depth.
        '''
        return self._get_bearing_property_along_pile_depth(propName= 'gammai')

    def getUnitWeightAtDepth(self, depth):
        ''' Return the value of the soil unit weight at the given depth.

        :param depth: desired depth.
        '''
        retval= None
        depths, values= self.getUnitWeightAlongDepth()
        interpolation= self._get_staircase_property_interpolation(propName= 'gammai', depths= depths, values= values)
        retval= float(interpolation(depth))
        return retval
    
    def getUnitMassAtDepth(self, depth):
        ''' Return the value of the soil unit mass at the given depth.

        :param depth: desired depth.
        '''
        retval= self.getUnitWeightAtDepth(depth)
        retval/= g
        return retval

    def getVerticalStressAtDepth(self, depth, verticalStressOnSurface):
        ''' Return the value of the vertical stress at the given depth.

        :param depth: desired depth.
        :param verticalStressOnSurface: additional stress on the soil surface.
        '''
        retval= verticalStressOnSurface
        depths, values= self.getUnitWeightAlongDepth()
        if(len(depths)>1):
            depth0= depths[0]
            v0= values[0]
            for depth1, v1 in zip(depths[1:], values[1:]):
                if(depth1<depth):
                    retval+= 0.5*(depth1-depth0)*(v0+v1)
                else:
                    v1= self.getUnitWeightAtDepth(depth)
                    retval+= 0.5*(depth-depth0)*(v0+v1)
                    break
                v0= v1
                depth0= depth1
        elif(len(depths)>0):
            retval= depth*values[0]
        else:
            className= type(self).__name__
            methodName= sys._getframe(0).f_code.co_name
            errMsg= '; not enough data to compute vertical pressure.'
            lmsg.error(className+'.'+methodName+errMsg)
            sys.exit(1)
        return retval
    
    def plotUnitWeightAlongDepth(self, unitConvFactor= 1e-3, unitSymbol= 'kN/m3'):
        ''' Plot the values of the soil unit weight along the pile depth.

        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, ci= self.getUnitWeightAlongDepth()
        if(ci is not None):
            tmp= [c*unitConvFactor for c in ci]
            self._plot_property_along_pile_depth(propName= '$\gamma$', depths= depthi, values= tmp, unitSymbol= unitSymbol)
            
    def getPileSkinFrictionBearingCapacityAlongDepth(self, characteristic):
        ''' Plot the values of skin friction bearing capacity of the pile 
            corresponding to different depths.

        :param characteristic: if true return the characteristic value, 
                               otherwise return the design one.
        '''
        if(characteristic):
            propName= 'rski'
        else:
            propName= 'rsdi'
        return self._get_bearing_property_along_pile_depth(propName= propName)
            
    def getPileSkinFrictionBearingCapacityAtDepth(self, depth, characteristic):
        ''' Return the value of the skin friction bearing capacity of the pile 
            at the given depth.

        :param depth: desired depth.
        :param characteristic: if true return the characteristic value, 
                               otherwise return the design one.
        '''
        retval= None
        bearingProperties= self.getBearingProperties()
        if(characteristic):
            propName= 'rski'
        else:
            propName= 'rsdi'
        if(propName in bearingProperties):
            depths, values= self.getPileSkinFrictionBearingCapacityAlongDepth(characteristic)
            interpolation= self._get_linear_property_interpolation(propName= propName, depths= depths, values= values)
            retval= float(interpolation(depth))
        return retval
    
    def getAccumulatedPileSkinFrictionBearingCapacityAtDepth(self, depth, characteristic):
        ''' Return the value of the total skin friction bearing capacity of the
            pile from its head to the given depth.

        :param depth: desired depth.
        :param characteristic: if true return the characteristic value, 
                               otherwise return the design one.
        '''
        retval= 0.0
        depths= self._get_sampled_depths()
        depth0= depths[0]
        for depth1 in depths[1:]:
            if(depth1<depth):
                deltaL= depth1-depth0
                deriv_rsk= self.getPileSkinFrictionBearingCapacityAtDepth(depth1, characteristic= characteristic)
                inc_rsk= deltaL*deriv_rsk
                retval+= inc_rsk
                depth0= depth1
            else:
                break;
        deltaL= depth-depth0
        deriv_rsk= self.getPileSkinFrictionBearingCapacityAtDepth(depth, characteristic= characteristic)        
        inc_rsk= deltaL*deriv_rsk
        retval+= inc_rsk
        depth0= depth1
        return retval
        
    def plotPileSkinFrictionBearingCapacityAlongDepth(self, characteristic, unitConvFactor= 1e-3, unitSymbol= 'kN'):
        ''' Plot the values of the skin friction bearing capacity along the
            pile depth.

        :param characteristic: if true return the characteristic value, 
                               otherwise return the design one.
        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, ri= self.getPileSkinFrictionBearingCapacityAlongDepth(characteristic)
        if(characteristic):
            propName= '$R_{sk}$'
        else:
            propName= '$R_{sd}$'
        if(ri is not None):
            tmp= [r*unitConvFactor for r in ri]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)
            
    def getPileEndBearingCapacityAlongDepth(self, characteristic):
        ''' Plot the values of end bearing capacity of the pile 
            corresponding to different depths.

        :param characteristic: if true return the characteristic value, 
                               otherwise return the design one.
        '''
        if(characteristic):
            propName= 'rbki'
        else:
            propName= 'rbdi'
        return self._get_bearing_property_along_pile_depth(propName= propName)
            
    def getPileEndBearingCapacityAtDepth(self, depth, characteristic):
        ''' Return the value of the end bearing capacity of the pile at the
            given depth.

        :param depth: desired depth.
        :param characteristic: if true return the characteristic value, 
                               otherwise return the design one.
        '''
        retval= None
        bearingProperties= self.getBearingProperties()
        if(characteristic):
            propName= 'rbki'
        else:
            propName= 'rbdi'
        if(propName in bearingProperties):
            depths, values= self.getPileEndBearingCapacityAlongDepth(characteristic)
            interpolation= self._get_linear_property_interpolation(propName= propName, depths= depths, values= values)
            retval= float(interpolation(depth))
        return retval
    
    def plotPileEndBearingCapacityAlongDepth(self, characteristic, unitConvFactor= 1e-3, unitSymbol= 'kN'):
        ''' Plot the values of the end bearing capacity along the pile depth.

        :param characteristic: if true return the characteristic value, 
                               otherwise return the design one.
        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, ri= self.getPileEndBearingCapacityAlongDepth(characteristic)
        if(characteristic):
            propName= '$R_{bk}$'
        else:
            propName= '$R_{bd}$'
        if(ri is not None):
            tmp= [r*unitConvFactor for r in ri]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)

    def getPileBearingCapacityAlongDepth(self, characteristic):
        ''' Plot the values of the total bearing capacity of the pile 
            corresponding to different depths.

        :param characteristic: if true return the characteristic value, 
                               otherwise return the design one.
        '''
        # if(characteristic):
        #     propName= 'rcki'
        # else:
        #     propName= 'rcdi'
        # return self._get_bearing_property_along_pile_depth(propName= propName)
        depths, rs_values= self.getAccumulatedPileSkinFrictionBearingCapacityAlongDepth(characteristic)
        rc_values= list()
        for depth, rs_value in zip(depths, rs_values):
            rb_value= self.getPileEndBearingCapacityAtDepth(depth)
            rb_values.append(rs_value+rb_value)
        return depths, rc_values
        
    def getPileBearingCapacityAtDepth(self, depth, characteristic):
        ''' Return the value of the total bearing capacity of the pile at the
            given depth.

        :param depth: desired depth.
        :param characteristic: if true return the characteristic value, 
                               otherwise return the design one.
        '''
        retval= self.getAccumulatedPileSkinFrictionBearingCapacityAtDepth(depth, characteristic)
        retval+= self.getPileEndBearingCapacityAtDepth(depth, characteristic)
        return retval
    
    def plotPileBearingCapacityAlongDepth(self, characteristic, unitConvFactor= 1e-3, unitSymbol= 'kN'):
        ''' Plot the values of the total bearing capacity along the pile depth.

        :param characteristic: if true return the characteristic value, 
                               otherwise return the design one.
        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, ri= self.getPileBearingCapacityAlongDepth(characteristic)
        if(characteristic):
            propName= '$R_{ck}$'
        else:
            propName= '$R_{cd}$'
        if(ri is not None):
            tmp= [r*unitConvFactor for r in ri]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)

    def getQuAlongDepth(self):
        ''' Return the uniaxial unconfined compressive strength of intact rock
            of the pile corresponding to different depths.

        '''
        return self._get_bearing_property_along_pile_depth(propName= 'qui')
            
    def getQuAtDepth(self, depth):
        ''' Return the value of the uniaxial unconfined compressive strength of 
            intact rock at the given depth.

        :param depth: desired depth.
        '''
        retval= None
        bearingProperties= self.getBearingProperties()
        if('qui' in bearingProperties):
            depths, values= self.getQuAlongDepth()
            interpolation= self._get_staircase_property_interpolation(propName= 'qui', depths= depths, values= values)
            retval= float(interpolation(depth))
        return retval
    
    def plotQuAlongDepth(self, unitConvFactor= 1e-3, unitSymbol= 'kN'):
        ''' Plot the uniaxial unconfined compressive strength of intact rock
            of the pile corresponding to different depths.

        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, qui= self.getQuAlongDepth()
        propName= '$q_{u}$'
        if(qui is not None):
            tmp= [qu*unitConvFactor for qu in qui]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)
            
    def getRockQualityDesignationAlongDepth(self):
        ''' Return the rock quality designation of the rock of the pile 
            corresponding to different depths.
        '''
        return self._get_bearing_property_along_pile_depth(propName= 'rqdi')
            
    def getRockQualityDesignationAtDepth(self, depth):
        ''' Return the value of the rock quality designation of the rock at the
            given depth.

        :param depth: desired depth.
        '''
        retval= None
        bearingProperties= self.getBearingProperties()
        if('rqdi' in bearingProperties):
            depths, values= self.getRockQualityDesignationAlongDepth()
            interpolation= self._get_staircase_property_interpolation(propName= 'rqdi', depths= depths, values= values)
            retval= float(interpolation(depth))
        return retval
    
    def plotRockQualityDesignationAlongDepth(self, unitConvFactor= 1.0, unitSymbol= ''):
        ''' Plot the rock quality designation of the rock of the pile 
            corresponding to different depths.

        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, rqdi= self.getRockQualityDesignationAlongDepth()
        propName= 'RQD'
        if(rqdi is not None):
            tmp= [rqd*unitConvFactor for rqd in rqdi]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)

    def getKhAlongDepth(self):
        ''' Return the horizontal modulus of subgrade reaction of the pile 
            corresponding to different depths.

        '''
        pileKhData= self.pileData['kh_data']
        depths= pileKhData['depthi']
        khi= pileKhData['khi']
        return depths, khi
            
    def getKhAtDepth(self, depth):
        ''' Return the value of the horizontal modulus of subgrade reaction 
            at the given depth.

        :param depth: desired depth.
        '''
        depths, values= self.getKhAlongDepth()
        interpolation= self._get_staircase_property_interpolation(propName= 'kh', depths= depths, values= values)
        return float(interpolation(depth))
                                                                  
    def plotKhAlongDepth(self, unitConvFactor= 1e-6, unitSymbol= '$MN/m^3$'):
        ''' Plot the horizontal modulus of subgrade reaction of the pile 
            corresponding to different depths.

        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, khi= self.getKhAlongDepth()
        propName= '$K_{h}$'
        if(khi is not None):
            tmp= [kh*unitConvFactor for kh in khi]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)
                    
    def getPyDashpotCAlongDepth(self):
        ''' Return the viscous damping term (dashpot) for lateral 
            displacement along the pile depth.

        '''
        return self._get_bearing_property_along_pile_depth(propName= 'pydashpotci')

    def getPyDashpotCAtDepth(self, depth, pileDiameter= None):
        ''' Return the value of the viscous damping parameter for lateral
            displacement at the given depth.

        :param depth: desired depth.
        :param pileDiameter: pile diameter (used only when no sampled data are
                             available).
        '''
        retval= None
        propName= 'pydashpotc'
        if(self._bearing_property_exists(propName)):
            depths, values= self.getDashpotCAlongDepth()
            interpolation= self._get_staircase_property_interpolation(propName= propName, depths= depths, values= values)
            if(interpolation is not None):
                retval= float(interpolation(depth))
        else: # No sampled data: use a simplified estimation.
            if(pileDiameter is not None):
                Vs= self.getShearWaveVelocityAtDepth(depth)
                rho= self.getUnitMassAtDepth(depth)
                # Gazetas and Dobry 1984. The 6 factor in the original
                # formula is replaced by a 4 because the soil model (PySimple1)
                # has already a dissipation mechanism.
                retval= 4*pileDiameter*rho*Vs
            else:
                className= type(self).__name__
                methodName= sys._getframe(0).f_code.co_name
                errMsg= '; pileDiameter is needed to etimate the viscous'
                errMsg+= ' damping parameter when no sampled data'
                errMsg+= ' are available.'
                lmsg.error(className+'.'+methodName+errMsg)
                sys.exit(1)
        return retval
                                                                  
    def plotPyDashpotCAlongDepth(self, unitConvFactor= 1e-3, unitSymbol= '$kN.s/m$'):
        ''' Plot the value of the viscous damping parameter for lateral
            displacement corresponding to different depths.

        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, dashpotCi= self.getDashpotCAlongDepth()
        propName= '$c$'
        if(dashpotCi is not None):
            tmp= [dashpotC*unitConvFactor for dashpotC in dashpotCi]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)

    def getPyViscousDampingTermAtDepth(self, depth, pileDiameter= None):
        ''' Return the viscous damping term (dashpot).

        :param depth: depth of the point of interest.
        :param pileDiameter: pile diameter (used only when no sampled data are
                             available).
        '''
        return self.getPyDashpotCAtDepth(depth, pileDiameter= pileDiameter)
        
    def getTzDashpotCAlongDepth(self):
        ''' Return the viscous damping term (dashpot) for vertical 
            displacement of the shaft along the pile depth.

        '''
        return self._get_bearing_property_along_pile_depth(propName= 'tzdashpotci')

    def getTzDashpotCAtDepth(self, depth, pileDiameter= None):
        ''' Return the value of the viscous damping parameter for vertical
            displacement of the shaft at the given depth.

        :param depth: desired depth.
        :param pileDiameter: pile diameter (used only when no sampled data are
                             available).
        '''
        retval= None
        propName= 'tzdashpotc'
        if(self._bearing_property_exists(propName)):
            depths, values= self.getDashpotCAlongDepth()
            interpolation= self._get_staircase_property_interpolation(propName= propName, depths= depths, values= values)
            if(interpolation is not None):
                retval= float(interpolation(depth))
        else: # No sampled data: use a simplified estimation.
            if(pileDiameter is not None):
                Vs= self.getShearWaveVelocityAtDepth(depth)
                rho= self.getUnitMassAtDepth(depth)
                perimeter= math.pi*pileDiameter
                # Approximation based on Novak work.
                retval= perimeter*rho*Vs
            else:
                className= type(self).__name__
                methodName= sys._getframe(0).f_code.co_name
                errMsg= '; pileDiameter is needed to etimate the viscous'
                errMsg+= ' damping parameter when no sampled data'
                errMsg+= ' are available.'
                lmsg.error(className+'.'+methodName+errMsg)
                sys.exit(1)
        return retval
                                                                  
    def plotTzDashpotCAlongDepth(self, unitConvFactor= 1e-3, unitSymbol= '$kN.s/m$'):
        ''' Plot the value of the viscous damping parameter for lateral
            displacement corresponding to different depths.

        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, dashpotCi= self.getDashpotCAlongDepth()
        propName= '$c$'
        if(dashpotCi is not None):
            tmp= [dashpotC*unitConvFactor for dashpotC in dashpotCi]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)

    def getTzViscousDampingTermAtDepth(self, depth, pileDiameter= None):
        ''' Return the viscous damping term (dashpot) for vertical 
            displacement along the shaft.

        :param depth: depth of the point of interest.
        :param pileDiameter: pile diameter (used only when no sampled data are
                             available).
        '''
        return self.getTzDashpotCAtDepth(depth, pileDiameter= pileDiameter)
            
    def getQzDashpotCAlongDepth(self):
        ''' Return the viscous damping term (dashpot) for vertical 
            displacement of the pile tip along depth.

        '''
        return self._get_bearing_property_along_pile_depth(propName= 'qzdashpotci')

    def getQzDashpotCAtDepth(self, depth, pileDiameter= None):
        ''' Return the value of the viscous damping parameter for vertical
            displacement of the pile tip at the given depth.

        :param depth: desired depth.
        :param pileDiameter: pile diameter (used only when no sampled data are
                             available).
        '''
        retval= None
        propName= 'qzdashpotc'
        if(self._bearing_property_exists(propName)):
            depths, values= self.getDashpotCAlongDepth()
            interpolation= self._get_staircase_property_interpolation(propName= propName, depths= depths, values= values)
            if(interpolation is not None):
                retval= float(interpolation(depth))
        else: # No sampled data: use a simplified estimation.
            if(pileDiameter is not None):
                G= self.getShearModulusAtDepth(depth)
                rho= self.getUnitMassAtDepth(depth)
                nu= self.getPoissonCoefficientAtDepth(depth)
                R= pileDiameter/2.0
                # Lysmer formula.
                retval= 3.4*R**2/(1-nu)*math.sqrt(rho*G)
            else:
                className= type(self).__name__
                methodName= sys._getframe(0).f_code.co_name
                errMsg= '; pileDiameter is needed to etimate the viscous'
                errMsg+= ' damping parameter when no sampled data'
                errMsg+= ' are available.'
                lmsg.error(className+'.'+methodName+errMsg)
                sys.exit(1)
        return retval
                                                                  
    def plotQzDashpotCAlongDepth(self, unitConvFactor= 1e-3, unitSymbol= '$kN.s/m$'):
        ''' Plot the value of the viscous damping parameter for vertical
            displacement of the pile tipo corresponding to different depths.

        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, dashpotCi= self.getDashpotCAlongDepth()
        propName= '$c$'
        if(dashpotCi is not None):
            tmp= [dashpotC*unitConvFactor for dashpotC in dashpotCi]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)

    def getQzViscousDampingTermAtDepth(self, depth, pileDiameter= None):
        ''' Return the viscous damping term (dashpot) for vertical 
            displacement of the pile tip.

        :param depth: depth of the point of interest.
        :param pileDiameter: pile diameter (used only when no sampled data are
                             available).
        '''
        return self.getQzDashpotCAtDepth(depth, pileDiameter= pileDiameter)
    
    def getDragResistanceAlongDepth(self):
        ''' Return the horizontal modulus of subgrade reaction of the pile 
            corresponding to different depths.

        '''
        return self._get_bearing_property_along_pile_depth(propName= 'drag_resistance_i')
    
    def getDragResistanceAtDepth(self, depth):
        ''' Return the value of the horizontal modulus of subgrade reaction 
            at the given depth.

        :param depth: desired depth.
        '''
        depths, values= self.getDragResistanceAlongDepth()
        interpolation= self._get_staircase_property_interpolation(propName= 'drag_resistance', depths= depths, values= values)
        return float(interpolation(depth))
                                                                  
    def plotDragResistanceAlongDepth(self, unitConvFactor= 1e-3, unitSymbol= '$kN$'):
        ''' Plot the horizontal modulus of subgrade reaction of the pile 
            corresponding to different depths.

        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, drag_resistance_i= self.getDragResistanceAlongDepth()
        propName= '$C_{d}$'
        if(drag_resistance_i is not None):
            tmp= [drag_resistance*unitConvFactor for drag_resistance in drag_resistance_i]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)

    def getShearModulusAlongDepth(self):
        ''' Return the horizontal modulus of subgrade reaction of the pile 
            corresponding to different depths.

        '''
        pileKhData= self.pileData['kh_data']
        depths= pileKhData['depthi']
        gi= pileKhData['gi']
        return depths, gi
            
    def getShearModulusAtDepth(self, depth):
        ''' Return the value of the horizontal modulus of subgrade reaction 
            at the given depth.

        :param depth: desired depth.
        '''
        retval= None
        depths, values= self.getShearModulusAlongDepth()
        interpolation= self._get_staircase_property_interpolation(propName= 'shear_modulus', depths= depths, values= values)
        if(interpolation is not None):
            retval= float(interpolation(depth))
        else:
            className= type(self).__name__
            methodName= sys._getframe(0).f_code.co_name
            errMsg= '; shear modulus is not available for pile: '
            errMsg+= str(self.code)
            errMsg+= '.'
            lmsg.error(className+'.'+methodName+errMsg)
            sys.exit(-1)
            
        return retval
                                                                  
    def plotShearModulusAlongDepth(self, unitConvFactor= 1e-6, unitSymbol= '$MPa$'):
        ''' Plot the horizontal modulus of subgrade reaction of the pile 
            corresponding to different depths.

        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, shear_modulus_i= self.getShearModulusAlongDepth()
        propName= '$G$'
        if(shear_modulus_i is not None):
            tmp= [shear_modulus*unitConvFactor for shear_modulus in shear_modulus_i]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)

    def getElasticModulusAlongDepth(self):
        ''' Return the elastic modulus of the soil corresponding to 
            different depths.

        '''
        pileKhData= self.pileData['kh_data']
        depths= pileKhData['depthi']
        emi= pileKhData['emi']
        return depths, emi
            
    def getElasticModulusAtDepth(self, depth):
        ''' Return the value of the elastic modulus at the given depth.

        :param depth: desired depth.
        '''
        retval= None
        depths, values= self.getElasticModulusAlongDepth()
        interpolation= self._get_staircase_property_interpolation(propName= 'elastic_modulus', depths= depths, values= values)
        if(interpolation is not None):
            retval= float(interpolation(depth))
        else:
            className= type(self).__name__
            methodName= sys._getframe(0).f_code.co_name
            errMsg= '; elastic modulus is not available for pile: '
            errMsg+= str(self.code)
            errMsg+= '.'
            lmsg.error(className+'.'+methodName+errMsg)
            sys.exit(-1)
            
        return retval
                                                                  
    def plotElasticModulusAlongDepth(self, unitConvFactor= 1e-6, unitSymbol= '$MPa$'):
        ''' Plot the elastic modulus of the soil corresponding to different
            depths.

        :param unitConvFactor: unit conversion factor.
        :param unitSymbol: unit simbol.
        '''
        depthi, elastic_modulus_i= self.getElasticModulusAlongDepth()
        propName= '$E$'
        if(elastic_modulus_i is not None):
            tmp= [elastic_modulus*unitConvFactor for elastic_modulus in elastic_modulus_i]
            self._plot_property_along_pile_depth(propName= propName, depths= depthi, values= tmp, unitSymbol= unitSymbol)

    def getPoissonCoefficientAtDepth(self, depth):
        ''' Return the poisson coefficient at the given depth.

        :param depth: desired depth.
        '''
        twoG= 2*self.getShearModulusAtDepth(depth)
        E= self.getElasticModulusAtDepth(depth)
        return (E/twoG-1.0)
        

    def getShearWaveVelocityAtDepth(self, depth):
        ''' Return the shear wave (S wave) velocity of the soil at the given
            depth.

        :param depth: desired depth.
        '''
        G= self.getShearModulusAtDepth(depth)
        retval= None
        if(G is not None):
            rho= self.getUnitMassAtDepth(depth)
            retval= math.sqrt(G/rho)
        return retval

    def getPressureWaveVelocityAtDepth(self, depth):
        ''' Return the pressure wave (P wave) velocity of the soil at the given
            depth.

        :param depth: desired depth.
        '''
        G= self.getShearModulusAtDepth(depth)
        retval= None
        if(G is not None):
            nu= self.getPoissonCoefficientAtDepth(depth)
            num= 2*G*(1-nu)
            rho= self.getUnitMassAtDepth(depth)
            denom= rho*(1-2*nu)
            retval= math.sqrt(num/denom)
        return retval
            
    def getPyParametersAtDepth(self, depth, pileDiameter, tributaryLength, gwtSwitch, verticalStressOnSurface= 0.0):
        '''  Compute the ultimate resistance (pult) according to API 
            recommendations (Reese and Van Impe, 2001 or API, 1987) for puSwitch= 1
            OR per the method of Brinch Hansen (1961) for puSwitch= 2 and the
            displacement at 50% lateral capacity (y50).

        :param depth: depth of the poing of interest (m).
        :param pileDiameter: pile diameter (m).
        :param tributaryLength: tributary length.
        :param gwtSwitch: gwtSwitch= 1, k soil above the groundwater table,
                          gwtSwitch= 2, k soil below the groundwater table,
        :param verticalStressOnSurface: vertical stress on the soil surface.
        '''
        #soilRho= self.getUnitMassAtDepth(depth) # density.
        sigV= self.getVerticalStressAtDepth(depth, verticalStressOnSurface) # Vertical stress.
        soilPhi= self.getInternalFrictionAngleAtDepth(depth) # internal friction angle.
        if(soilPhi is not None): # it's a soil.
            soilCu= self.getCohesionAtDepth(depth)
            pult, y50= pytzqzf.get_py_param(pyDepth= depth, phi= soilPhi, cu= soilCu, sigV= sigV, b= pileDiameter, tribLength= tributaryLength, puSwitch= self.puSwitch, kSwitch= self.kSwitch, gwtSwitch= gwtSwitch)
        else: # it's a rock.
            y50= self.rock_py50 # horizontal displacement corresponding to
                                # one-half the ultimate soil resistance
                                # for rocks.
            kh= self.getKhAtDepth(depth)
            pult= 2*y50*kh # Assume elastic response until yield.
        assert (pult>0)
        assert (y50>0)
        return pult, y50
    
    def getTzParametersAtDepth(self, depth, pileDiameter, tributaryLength, verticalStressOnSurface= 0.0, drilledShaft= True):
        ''' Return the ultimate resistance, tult, and displacement at 50% 
            mobilization of tult, z50, for use in t-z curves for cohesionless
            soil.

        :param depth: depth of the poing of interest (m).
        :param pileDiameter: pile diameter (m).
        :param tributaryLength: tributary length.
        :param verticalStressOnSurface: vertical stress on the soil surface.
        :param drilledShaft: true when the pile is drilled instead of driven.
        '''
        sigV= self.getVerticalStressAtDepth(depth, verticalStressOnSurface) # Vertical stress.
        porePressure= self.getPorePressureAtDepth(depth) # pore pressure.
        soilPhi= self.getInternalFrictionAngleAtDepth(depth) # internal friction angle.
        if(soilPhi is not None): # it's a soil.
            soilCu= self.getCohesionAtDepth(depth) # soil cohesion.
            tult, tz50= pytzqzf.get_tz_param(phi= soilPhi, su= soilCu, b= pileDiameter, sigV= sigV, porePressure= porePressure, tribLength= tributaryLength, drilledShaft= drilledShaft)
            sampled_tult_data= self.getPileSkinFrictionBearingCapacityAtDepth(depth, characteristic= True)
            if(sampled_tult_data is not None):
                tult= sampled_tult_data
        else: # it's a rock.
            tz50= self.rock_tz50 # vertical displacement corresponding to
                                 # one-half the ultimate skin friction
                                 # resistance for rocks.
            tult= self.getPileSkinFrictionBearingCapacityAtDepth(depth, characteristic= True)*tributaryLength
        assert (tult>0)
        assert (tz50>0)
        return tult, tz50
    
    def getQzParametersAtDepth(self, depth, pileDiameter, verticalStressOnSurface= 0.0, drilledShaft= True):
        '''  Return the ultimate resistance, qult, and displacement at 50% 
            mobilization of qult, z50, for use in q-z curves for cohesionless
            soil.

        :param depth: depth of the poing of interest (m).
        :param pileDiameter: pile diameter (m).
        :param verticalStressOnSurface: additional stress on the soil surface.
        :param drilledShaft: true when the pile is drilled instead of driven.
        '''
        soilPhi= self.getInternalFrictionAngleAtDepth(depth) # internal friction angle.
        if(soilPhi is not None): # it's a soil.
            sigV= self.getVerticalStressAtDepth(depth, verticalStressOnSurface) # Vertical stress.
            soilCu= self.getCohesionAtDepth(depth) # soil cohesion.
            soilG= self.getShearModulusAtDepth(depth) # soil shear modulus.
            qult, qz50= pytzqzf.get_qz_param(qzDepth= depth, phi= soilPhi, su= soilCu, b= pileDiameter, sigV= sigV, G= soilG, drilledShaft= drilledShaft)
            # If the end bearing capacity is already calculated for this soil
            # take that value:
            sampled_qult_data= self.getPileEndBearingCapacityAtDepth(depth, characteristic= True)
            if(sampled_qult_data is not None):
                qult= sampled_qult_data
        else: # it's a rock.
            qult= self.getPileEndBearingCapacityAtDepth(depth, characteristic= True)
            qz50= 0.04*pileDiameter # vertical displacement corresponding to one-half the ultimate 
                                    # end bearing resistance for rocks.
        assert (qult>0)
        assert (qz50>0)
        return qult, qz50

class SoilSampledDataSet(object):
    ''' Class to store the values of the geotechnical parameters for many piles.
    '''
    def __init__(self, pile_data_set= None):
        ''' Constructor.

        :param pile_data_set: dictionary containing the geotechnical data of the
                              piles.
        '''
        if(pile_data_set):
            self._create_piles_from_data_set(pile_data_set)

    def _create_piles_from_data_set(self, pile_data_set):
        ''' Create the SoilSampledData objects from the given data
            set.

        :param pile_data_set: dictionary containing the geotechnical data of the
                              piles.
        '''
        if(pile_data_set):
            self.pileDataSet= dict()
            for code in pile_data_set:
                pileData= pile_data_set[code]
                self.pileDataSet[code]= SoilSampledData(code= code, pile_data= pileData)
        
    def readFromFile(self, inputFileName):
        ''' Read the geotechnical data from the given file.

        :param inputFileName: name of the input file.
        '''
        with open(inputFileName, 'r') as f:
            pile_data_set= json.load(f)
            self._create_piles_from_data_set(pile_data_set)

    def __str__(self):
        retval= ""        
        for pile_key in self.pileDataSet:
            pile_parameters= self.pileDataSet[pile_key]
            retval+= str(pile_parameters)+'\n'
        return retval

    def getCodes(self):
        ''' Return a list of the pile codes defined in the stored data.'''
        return list(self.pileDataSet.keys())

    def getSoilSampledData(self, code):
        ''' Return the SoilSampledData object corresponding to the
            given code.

        :param code: code of the pile of interest.
        '''
        return self.pileDataSet[code]

                

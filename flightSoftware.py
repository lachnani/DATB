# -*- coding: utf-8 -*-
"""
Created on Sat Oct  3 11:01:08 2026

@author: Hakim Lachnani
"""

import numpy as np
from numpy import linalg as la
from enum import IntEnum, auto

from dynamics import dynamicsUtils as du
from dynamics import orbit as orb
from kinematics import kinematicsUtils as ku
from navigation import estimator
from navigation import kalmanFilter
from mathematics import mathematicsUtils as mu 
from control import posVelCtrl as pvc
from control import elCtrl as elc
from control import dvCtrl as dvc

"""
Define enumerations for FSW
"""

class NavigationFilterType(IntEnum):
    DIF = 0
    IRF = auto()
    D_DIF = auto()
    D_IRF = auto()

class GuidanceMode(IntEnum):
    IDLE = 0 
    FORMATION_MAINTENANCE = auto()
    POSITION_MAINTENANCE = auto()
    WAYPOINT_GUIDANCE = auto()

class GuidanceFrame(IntEnum):
    RECT = 0 
    CURV = auto()
    INR = auto()
    
class GuidanceStates(IntEnum):
    POSVEL = 0 
    DOE = auto()
    DEE = auto()
    ROE = auto()
    CLROE = auto()
    
class ControlMode(IntEnum):
    IDLE = 0 
    ACTIVE = 1
    
class ControlType(IntEnum):
    PD = 0
    LQR = auto()
    SMC = auto()
    PSEUDOINV = auto()
    
class ControlCmdMode(IntEnum):
    CONTINUOUS = 0
    IMPULSIVE = auto()
    
    
"""
Main FSW Class
"""

class Main:
    
    def __init__(
            self,
            tJ2000, fswCycleTime, # Common parameters
            bufferDepth = 1, # Navigation parameters
            fswCycPerCtrlCyc = 1 # Control parameters
            ):
        
        # Initialize Time
        self.tJ2000 = tJ2000
        self.fswCycleTime = fswCycleTime
        
        # Initialize Navigation Struct
        self.nav = Navigation(self.tJ2000, bufferDepth)
        
        # Initialize Guidance Struct
        self.guid = Guidance(self.tJ2000)
        
        # Initialize Control Struct
        self.ctrl = Control(self.tJ2000, fswCycleTime, fswCycPerCtrlCyc)        
        
    def cycle(self, 
              dcmInr2Los, 
              measAvailable = False, 
              meas = np.zeros((4,)), 
              measType = "ANGLES_RANGE"):
        
        # Propagate time
        self.tJ2000 = self.tJ2000 + self.fswCycleTime
        
        # Navigation
        self.nav.attitudeDetermination(dcmInr2Los)
        if self.nav.fltrInit == True:
            self.nav.propagate(self.fswCycleTime, self.ctrl.aCtrlInEci)
            if measAvailable == True:
                self.nav.update(meas, measType)
            self.nav.runChecks()
            self.nav.sync()
        
        # Guidance
        self.guid.cycle(self.tJ2000, self.nav)
        
        # Control
        self.ctrl.cycle(self.tJ2000, self.nav, self.guid)
        
    
class Navigation:   
    
    def __init__(
            self,
            tJ2000, bufferDepth):
        
        # Initialize Time
        self.tJ2000 = tJ2000
        
        # Set default constants
        self.mu = orb.MU_EARTH
        
        # Set filter status
        self.fltrInit = False
        self.fltrConverged = False
        self.fltrDiverged = False
        self.fltrCorrupted = False
        self.fltrConsistent = True
        self.fltrUnderweight = False
        
        # Initialize deputy states
        self.deputyPosInr = np.zeros((3,))
        self.deputyVelInr = np.zeros((3,))
        self.deputyEqEl = np.zeros((6,))
        self.deputyOrbEl = np.zeros((6,))
        self.deputyMeanMotion = 0.0
        self.deputySmaVar = 0.0 
        self.deputyInEclipse = False
        
        # Initialize chief states
        self.chiefPosInr = np.zeros((3,))
        self.chiefVelInr = np.zeros((3,))
        self.chiefEqEl = np.zeros((6,))
        self.chiefOrbEl = np.zeros((6,))
        self.chiefMeanMotion = 0.0
        self.chiefSmaVar = 0.0 
        self.chiefInEclipse = False
        
        # Initialize RIC frame
        self.dcmInr2Ric = np.zeros((3,3))
        self.dcmInr2Los = np.zeros((3,3))
        
        # Initialize Relative States
        self.relPosRectRic = np.zeros((3,))
        self.relVelRectRic = np.zeros((3,))
        self.relPosCurvRic = np.zeros((3,))
        self.relVelCurvRic = np.zeros((3,))
        self.diffOrbEl = np.zeros((6,))
        self.diffEqEl = np.zeros((6,))
        self.relOrbEl = np.zeros((6,))
        self.rectClroe = np.zeros((6,))
        self.curvClroe = np.zeros((6,))
        
        # Initialize environmental parameters
        self.losEarthAng = 0.0 
        self.losMoonAng = 0.0 
        self.losSunAng = 0.0 
        
        # Initialize measurement parameters
        self.rng = 0.0 
        self.rngRate = 0.0 
        
        # Initialize Buffer
        self.bffr = kalmanFilter.Buffer(bufferDepth, 4, 12)
        
        
    def configureFilter(self, 
                        deputyProcNoiseRic, chiefProcNoiseRic, relProcNoiseRic,
                        dvVar, measCov, deputyPert = None, chiefPert = None,
                        alpha = 0, beta = 0):
        
        self.fltrDeputyProcNoiseRic = deputyProcNoiseRic
        self.fltrChiefProcNoiseRic = chiefProcNoiseRic
        self.fltrRelProcNoiseRic = relProcNoiseRic
        self.fltrDvVar = dvVar
        self.fltrMeasCov = measCov
        self.fltrDeputyPert = deputyPert
        self.fltrChiefPert = chiefPert
        self.fltrAlpha = alpha
        self.fltrBeta = beta
        
        # Account for missing drag terms
        if not self.fltrDeputyPert["drag"]:
            self.fltrDeputyPert["Cd"] = 0.0
            self.fltrDeputyPert["normalizedArea"] = 0.0
        if not self.fltrChiefPert["drag"]:
            self.fltrChiefPert["Cd"] = 0.0
            self.fltrChiefPert["normalizedArea"] = 0.0
        

    def initFilter(self, filterType,
                   dcmInr2Los,
                   deputyPosInr, deputyVelInr, deputyCovInr, 
                   chiefPosInr, chiefVelInr, chiefCovInr
                   ):
        
        # Assign filter type
        self.fltrType = NavigationFilterType[filterType]
        
        # Initialize filter
        if "DIF" in self.fltrType.name:
            if self.fltrType == NavigationFilterType.D_DIF:
                coupling = False
            else:
                coupling = True
            self.fltr = estimator.DualInertialFilter(
                coupling,
                self.tJ2000, 
                dcmInr2Los,
                chiefPosInr, chiefVelInr, chiefCovInr, 
                deputyPosInr, deputyVelInr, deputyCovInr, 
                self.fltrChiefProcNoiseRic, self.fltrDeputyProcNoiseRic, 
                self.fltrDvVar, self.fltrMeasCov,
                self.fltrChiefPert, self.fltrDeputyPert,
                self.fltrAlpha, self.fltrBeta)
        elif "IRF" in self.fltrType.name:
            if self.fltrType == NavigationFilterType.D_IRF:
                coupling = False
            else:
                coupling = True
            self.fltr =  estimator.InertialRelativeFilter(
                coupling,
                self.tJ2000, 
                dcmInr2Los,
                chiefPosInr, chiefVelInr, chiefCovInr, 
                deputyPosInr, deputyVelInr, deputyCovInr, 
                self.fltrChiefProcNoiseRic, self.fltrDeputyProcNoiseRic, self.fltrRelProcNoiseRic,
                self.fltrDvVar, self.fltrMeasCov,
                self.fltrChiefPert, self.fltrDeputyPert,
                self.fltrAlpha, self.fltrBeta)
        else:
            raise ValueError("Nav filter not correctly initialized!")
        
        # Mark the filter as initialized
        self.fltrInit = True
        
        # Sync filter states
        self.fltr.sync()
        
    def attitudeDetermination(self, dcmInr2Los):
        
        # Update Inr2Los DCM
        self.dcmInr2Los = dcmInr2Los
        
        # Update filter attitude estimate
        self.fltr.attUpdate(self.dcmInr2Los)
        
        
    def propagate(self, dt, aCtrlInEci):
        
        # Update time
        self.tJ2000 = self.tJ2000 + dt
        
        # Propagate Nav Filter
        self.fltr.propagate(dt, aCtrlInEci)
        
        # Update output states
        self.sync()
        
    def update(self, meas, measType):
        
        # Update Nav Filter
        self.fltr.update(meas, measType)
        
        # Update buffer
        self.bffr.update(self.fltr.tJ2000, self.fltr.x, self.fltr.measResidual, self.fltr.nis)
        
        # Update output states
        self.sync()
        
    def runChecks(self):
        
        # For now, just check corruption
        self.checkCorruption()
        
    def checkConvergence(self):
        
        # TODO: Add a check
        self.fltrConverged = False
        
    def checkDivergence(self):
        
        # TODO: Add a check
        self.fltrDiverged = False
        
    def checkCorruption(self):
        
        self.fltrCorrupted = False
        
        # Check positive definiteness
        if not kalmanFilter.checkPositiveDefinite(self.fltr.P):
            self.fltrCorrupted = True
        
    def checkConsistency(self):
        
        # TODO: Add a check
        self.fltrConsistent = True
        
    def sync(self):
        
        # Statuses
        self.fltrUnderweight = self.fltr.underweighting
        
        # Deputy and Chief inertial states
        self.deputyPosInr = self.fltr.deputyPosInr
        self.deputyVelInr = self.fltr.deputyVelInr
        self.chiefPosInr = self.fltr.chiefPosInr
        self.chiefVelInr = self.fltr.chiefVelInr 
        
        # Deputy and Chief orbit elements
        ku.rv2ee(self.mu, self.deputyPosInr, self.deputyVelInr, self.deputyEqEl)
        ku.rv2oe(self.mu, self.deputyPosInr, self.deputyVelInr, self.deputyOrbEl)
        ku.rv2ee(self.mu, self.chiefPosInr, self.chiefVelInr, self.chiefEqEl)
        ku.rv2oe(self.mu, self.chiefPosInr, self.chiefVelInr, self.chiefOrbEl)
        
        # Mean Motion 
        self.deputyMeanMotion = ku.meanMotion(self.mu, self.deputyOrbEl[0])
        self.chiefMeanMotion = ku.meanMotion(self.mu, self.chiefOrbEl[0]) 
            
        # Semimajor Axis variance
        self.deputySmaVar = ku.smaVariance(self.mu, self.deputyPosInr, self.deputyVelInr, self.deputyOrbEl[0], self.fltr.deputyCovInr)
        self.chiefSmaVar = ku.smaVariance(self.mu, self.chiefPosInr, self.chiefVelInr, self.chiefOrbEl[0], self.fltr.chiefCovInr)
    
        # Eclipse status
        self.deputyInEclipse = du.eclipse(self.deputyPosInr, self.fltr.sun.rUnit)
        self.chiefInEclipse = du.eclipse(self.chiefPosInr, self.fltr.sun.rUnit)
        
        # Convert relative states
        ku.rv2ric(self.chiefPosInr, self.chiefVelInr, self.deputyPosInr, self.deputyVelInr, self.relPosRectRic, self.relVelRectRic)
        ku.rectRic2curvRic(self.chiefPosInr, self.chiefVelInr, self.relPosRectRic, self.relVelRectRic, self.relPosCurvRic, self.relVelCurvRic)
        # TODO: Fix to wrap angles appropriately...
        self.diffOrbEl = self.deputyOrbEl - self.chiefOrbEl
        self.diffEqEl = self.deputyEqEl - self.chiefEqEl
        ku.oe2roe(self.chiefOrbEl, self.deputyOrbEl, self.relOrbEl)
        ku.ric2clroe(self.relPosRectRic, self.relVelRectRic, self.chiefMeanMotion, 0, self.rectClroe)
        ku.ric2clroe(self.relPosCurvRic, self.relVelCurvRic, self.chiefMeanMotion, 0, self.curvClroe)
        
        # Frames
        ku.dcmInr2Ric(self.chiefPosInr, self.chiefVelInr, self.dcmInr2Ric)
            
        # Compute Environment Parameters
        self.losEarthAng, self.losMoonAng, self.losSunAng = \
            ku.envAngles(self.chiefPosInr, self.deputyPosInr, self.fltr.moon.r, self.fltr.sun.r)
        self.visibilityAng = ku.visibilityAngle(self.chiefPosInr, self.deputyPosInr, self.fltr.sun.r)
          
        # Compute measurement parameters
        self.rng = la.norm(self.relPosRectRic)
        self.rngRate = np.dot(self.relPosRectRic, self.relVelRectRic) / self.rng
        

class Guidance:
    
    def __init__(
            self,
            tJ2000):
        
        # Initialize Time
        self.tJ2000 = tJ2000
        
        # Set default DCMs
        self.dcmRic2Los = np.zeros((3,3))
        self.dcmInr2Los = np.zeros((3,3))   
        
        # Set default guidance mode
        self.guidMode = GuidanceMode(0)
        self.guidActive = False
        self.guidFrame = GuidanceFrame(0)
        self.guidStates = GuidanceStates(0)
        
        # Set default guidance DV
        self.guidDv = False
        self.dv = np.zeros(3,)
        
        # Zero guidance error
        self.relPosErr = np.zeros(3,)
        self.relVelErr = np.zeros(3,)
        self.frmErr    = np.zeros(6,)
        
        # Set passive safety params
        self.indefinitePs = False
        self.operationalPs = False
        self.operationalTimeHorizon = 0 
        self.othOrbitNum = 0
        
    def cycle(self, tJ2000, nav):
        
        # Update time
        self.tJ2000 = tJ2000
        
        # Run attitude guidance
        self.attitudeGuidance(nav.relPosRectRic, nav.dcmInr2Ric)
        
        # Run translational guidance
        self.translationalGuidance(nav)
    
    def attitudeGuidance(self, relPosRectRic, dcmInr2Ric):
        # Determine LOS frame
        ku.dcmRic2Los(relPosRectRic, self.dcmRic2Los)
        self.dcmInr2Los = np.matmul(self.dcmRic2Los, dcmInr2Ric)  
        
    def passiveSafety(self, nav):
        # Determine the indefinite passive safety
        self.indefinitePs = False
        
        # Determine the operational passive safety
        if not self.indefinitePs:
            self.operationalPs = False
        
    def translationalGuidance(self, nav):
        
        # Compute guidance states
        self.guidanceState()
        
        # Compute guidance error
        if self.guidActive and self.guidStates == GuidanceStates.POSVEL:
            # Compute pos/vel guidance error
            if self.guidFrame == GuidanceFrame.RECT:
                self.guidanceError(nav.relPosRectRic, nav.relVelRectRic)
            elif self.guidFrame == GuidanceFrame.CURV:
                self.guidanceError(nav.relPosCurvRic, nav.relPosCurvRic)
        elif self.guidActive:
            # Compute element based guidance error
            if self.guidStates == GuidanceStates.CLROE:
                if self.guidFrame == GuidanceFrame.RECT:
                    self.frmErr = self.frm - nav.rectClroe
                elif self.guidFrame == GuidanceFrame.CURV:
                    self.frmErr = self.frm - nav.curvClroe
        else:
            # Zero guidance error
            self.relPosErr = np.zeros(3,)
            self.relVelErr = np.zeros(3,)
        
    def guidanceState(self):    
        # Intially zero-out guidance
        self.guidActive = False
        self.guidDv = False
        # Compute guidance state as relative position and velocity in RIC
        if self.guidMode == GuidanceMode.FORMATION_MAINTENANCE:
            # Maintain the formation based on elements
            self.guidActive = True
            self.frm = self.frmDes
                    
        elif self.guidMode == GuidanceMode.POSITION_MAINTENANCE:
            # Maintain a reltaive position
            self.guidActive = True
            self.guidStates = GuidanceStates.POSVEL
            self.relPos = self.relPosDes
            self.relVel = np.zeros(3,)
            
        elif self.guidMode == GuidanceMode.WAYPOINT_GUIDANCE:
            # Follow a waypoint table
            self.guidActive = True
            self.guidStates = GuidanceStates.POSVEL
            # If at the burn epoch, compute dv to next burn
            
            # Otherwise, compute guidance state to the next waypoint
            
    def guidanceError(self, relPosNav, relVelNav):
        # Compute guidance error is est - desired
        self.relPosErr = relPosNav - self.relPos
        self.relVelErr = relVelNav - self.relVel
        
    def setDesiredFormation(self, frmDes, states, frame = 'RECT'):
        # Set mode to formation maintenance
        self.guidMode = GuidanceMode.FORMATION_MAINTENANCE
        # Set guidance states and frame
        self.guidStates = GuidanceStates[states]
        self.guidFrame  = GuidanceFrame[frame]
        self.frmDes = frmDes
        
    def setDesiredPosition(self, relPosDes, frame = 'RECT'):
        # Set mode to position maintenance
        self.guidMode = GuidanceMode.POSITION_MAINTENANCE
        # Set the guidance states and frame
        self.guidStates = GuidanceStates.POSVEL
        self.guidFrame = GuidanceFrame[frame]
        self.relPosDes = relPosDes
        
        
    
class Control:
    
    def __init__(
            self,
            tJ2000, fswCycleTime, fswCycPerCtrlCyc):
        
        # Initialize time
        self.tJ2000 = tJ2000
        
        # Define cycle time and control period
        self.fswCycleTime     = fswCycleTime
        self.fswCycPerCtrlCyc = fswCycPerCtrlCyc
        
        # Initialize the control cycle counters and flags
        self.ctrlCntr = 0
        self.dvInProgress = False
        
        # Set the acceleration limits
        self.setAccLims()
        
        # Set default acceleration vectors
        self.zeroControl()
        
        # Set default control mode and type
        self.ctrlMode = ControlMode(0)
        self.ctrlActive = False
        self.ctrlStates = GuidanceStates(0)
        self.ctrlFrame = GuidanceFrame(0)
        self.ctrlType = ControlType(0)
        
        # Set default command mode
        self.cmdMode = ControlCmdMode(0)
        
    def cycle(self, tJ2000, nav, guid):
        
        # Update time
        self.tJ2000 = tJ2000
        
        # Only perform control if the mode is not idle
        if self.ctrlMode == ControlMode.ACTIVE and guid.guidActive:
            # Set control to active
            self.ctrlActive = True
            # Sync to guidance
            self.syncToGuidance(guid)
            # Check for guidance DV this cycle
            if guid.guidDv == True:
                # Execute the DV requested by the guidance task.
                # This overwrites other feedback control
                self.dvInProgress = True
                accDv, self.ctrlCntr = dvc.limitDv(
                    guid.dv, self.accMax, self.fswCycleTime, self.fswCycPerCtrlCyc)
                self.aFfInRic, aFfInEci = dvc.accFrame(accDv, guid.guidFrame, nav.dcmInr2Ric)
                self.aFbInRic   = np.zeros(3,)
                self.aFbInEci   = np.zeros(3,)
                self.decrementCounter()
                
            elif self.dvInProgress is True and self.ctrlCntr > 0:
                # Continue burn which is executing
                self.decrementCounter()
    
            else:
                # Cleanup any DV burn flags if needed
                if self.dvInProgress is True:
                    self.dvInProgress = False
                    self.aFfInRic     = np.zeros(3,)
                    self.aFfInEci     = np.zeros(3,)
                    
                # If the counter has reached zero, execute control
                if self.ctrlCntr < 1:
                    # Execute feedback control and reset the counter
                    self.feedback(nav, guid)
                    self.decrementCounter()
                    
            # Sum the control efforts
            self.sumControl()
            
            # Limit the control
            self.limitControl()
        else:
            # Set control to inactive
            self.ctrlActive = False
            self.zeroControl()
        
    def syncToGuidance(self, guid):
        if self.guidActive is False:
            self.ctrlMode = ControlMode.IDLE
        self.ctrlStates = guid.guidStates
        self.ctrlFrame  = guid.guidFrame
        
    def decrementCounter(self):
        self.ctrlCntr = self.ctrlCntr - 1

    def zeroControl(self):
        self.aFfInRic   = np.zeros(3,)
        self.aFfInEci   = np.zeros(3,)
        self.aFbInRic   = np.zeros(3,)
        self.aFbInEci   = np.zeros(3,)
        self.aCtrlInRic = np.zeros(3,)
        self.aCtrlInEci = np.zeros(3,)
        
    def sumControl(self):
        self.aCtrlInRic = self.aFfInRic + self.aFbInRic
        self.aCtrlInEci = self.aFfInEci + self.aFbInEci

    def limitControl(self):
        self.aCtrlInRic = dvc.limitAcc(self.aCtrlInRic, self.accMin, self.accMax)
        self.aCtrlInEci = dvc.limitAcc(self.aCtrlInEci, self.accMin, self.accMax)

    def setFeedbackCtrlLaw(self, 
                           ctrlStates,
                           ctrlType,
                           params):
        
        # Set control mode and type
        self.ctrlStates = GuidanceStates[ctrlStates]
        self.ctrlType = ControlType[ctrlType]
        
        # Set feedback control law depending upon mode and tpe
        if self.ctrlStates == GuidanceStates.POSVEL:
            # Pos/Vel control
            if self.ctrlType == ControlType.PD:
                # Pos/Vel PD
                self.fbc = pvc.pd(params["Kp"], params["Kd"])
                
            elif self.ctrlType == ControlType.LQR:
                # Pos/Vel LQR
                self.fbc = pvc.lqr(
                    params["A"], params["B"], 
                    params["Q"], params["R"])
                
            elif self.ctrlType == ControlType.SMC:
                # Pos/Vel SMC
                self.fbc = pvc.smc(
                    params["f"],
                    params["K"],
                    params["k"], params["a"], params["d"], params["b0"],
                    params["e"])
            
        else:
            # Element based control
            if self.ctrlType == ControlType.LQR:
                # Element LQR
                self.fbc = elc.lqr(
                    params["A"], params["B"], 
                    params["Q"], params["R"])
                
            elif self.ctrlType == ControlType.PSEUDOINV:
                # Element Pseudo-inverse
                self.fbc = elc.pseudoInverse(params["B"], params["K"])    
                
    def feedback(self, nav, guid):
        
        # Zero acceleration vector
        self.aFbInRic = np.zeros((3,))
        self.aFbInEci = np.zeros((3,))
        
        # Check the controller mode            
        if self.ctrlStates == GuidanceStates.POSVEL:
            # Compute position and velocity control
            self.aFbInRic = self.fbc.controlLaw(guid.relPosErr,
                                                 guid.relVelErr)
        else:
            # Compute element based control
            self.aFbInRic = self.fbc.controlLaw(guid.frmErr)
            
        # Rotate to inertial frame
        self.aFbInEci = mu.rotateVec(nav.dcmInr2Ric.T, self.aFbInRic)
        
        # If the commanding mode is set to impulsive, check the pulse counter.
        # If it is zero, execute the entire pulse period's worth of 
        # acceleration this cycle. Otherwise, decrement the counter
        if self.cmdMode == ControlCmdMode.IMPULSIVE:
            # Set the accelerations equal to what they would be for a zero-
            # order hold
            self.aFbInRic = self.aFbInRic * self.fswCycPerCtrlCyc
            self.aFbInEci = self.aFbInEci * self.fswCycPerCtrlCyc
        
    def setAccLims(self, accMin = 0.0, accMax = np.inf):
        self.accMin = accMin
        self.accMax = accMax
    
        
    
        
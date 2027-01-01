# -*- coding: utf-8 -*-
"""
Created on Tue Mar 18 15:38:52 2025

@author: Hakim Lachnani
"""

from scipy.spatial.transform import Rotation as R
import numpy as np
import time

from dynamics import formation as frm
from dynamics import orbit as orb
from guidance import passiveSafety as ps
from kinematics import kinematicsUtils as uKin
from navigation import measurements as meas
from navigation import kalmanFilter
from navigation import estimator
import logger


class Simulator():
    """ Base Simulation Class
    
    Attributes
    ----------
    t : float
        time 
    frm: Formation
        Formation with chief and deputy
    fsw: FlightSoftware
        deputy flight software
    """
    
    def __init__(
            self, settings,
            formation, flightsoftware, quiet = False
            ):
        
        # Initialize simulation
        self.t = 0 
        self.cycle = 1
        self.quiet = quiet
        
        # Save start time
        self.startTime = time.time()
        
        self.settings = settings
        self.kovType = self.settings["dynamics"]["kov"]["type"]
        if self.kovType == "PRISM" or self.kovType == "PRISM_CURV":
            self.kovLim = np.array([self.settings["dynamics"]["kov"]["R"], \
                                    self.settings["dynamics"]["kov"]["I"], \
                                    self.settings["dynamics"]["kov"]["C"]])
        elif self.kovType == "SPHERE":
            self.kovLim = self.settings["dynamics"]["kov"]["range"]
        elif self.kovType == "ELIPSOID":
            # TODO
            self.kovLim = 0
        
        # Initialize Formation
        self.frm = formation
        self.frm.settings = self.settings["formation"]
        
        # Initialize FSW
        self.fsw = flightsoftware 
        
        # Update attitudes
        self.attControl()
        
        # Compute tip and tilt angles
        if (self.settings["formation"]["measurements"] == True):
            self.calculateTruthMeas()
        
        # Burn perturbations
        self.burnPertAngDeg = 0.0 
        self.burnPertMagPerc = 0.0
        
        self.initStatus()
        if self.status and self.settings["log"]["status"]:
            # Initialize log
            self.log = logger.Log(np.int64(np.ceil(self.settings["simDuration"]/self.settings["log"]["dt"]))+1, self.settings)
            self.log.kovType = self.kovType
            self.log.kovLim = self.kovLim
            self.updateLog()
            
        if self.status == True and not self.quiet:
            print("SIM:", settings["name"], "initialized")
        
    def initStatus(self):
        """
        Check initial sim status

        Returns
        -------
        None.

        """
        
        self.status = True
        
        # Confirm dynamics are on
        if self.settings["dynamics"]["status"] == False:
            print("SIM: Dynamics are off! Terminating!")
            self.status = False
        
        # Confirm dynamics dt is the smallest
        if ((self.settings["dynamics"]["dt"] > self.settings["log"]["dt"]) or
            (self.settings["dynamics"]["dt"] > self.settings["fsw"]["dt"])):
            print("SIM: Dynamics dt is too large! Terminating!")
            self.status = False
            
        # Confirm all dts are a multiple of dynamics dt 
        # TODO: This has issues with floating point numbers in FSW
        # We will need to use cycles to cue tasks instead
        if ((self.settings["log"]["dt"] % self.settings["dynamics"]["dt"] != 0.0) or
            (self.settings["fsw"]["dt"] % self.settings["dynamics"]["dt"] != 0.0)):
            print("SIM: Incompatible task frequencies! Terminating!")
            self.status = False
            
    
    def checkStatus(self):
        """
        Check sim status

        Returns
        -------
        None.

        """
        
        # Confirm all the times agree
        if ((self.t != self.frm.t) or
            (self.t != self.frm.chief.t) or
            (self.t != self.frm.deputy.t)):
            print("SIM: Formation times mismatched! Terminating!")
            self.status = False
            
        # End the sim if beyond the pre-defined sim duration
        if self.t > self.settings["simDuration"]:
            self.terminate()
        
    
    def runUntil(self, t):
        """
        Runs simulation to given time

        Parameters
        ----------
        t : float
            time to run until

        Returns
        -------
        None.

        """
        
        while self.t < t and self.status == True:
            
            self.cycle += 1
            
            # Propagate translational dynamics
            if self.settings["dynamics"]["status"] == True:
                self.frm.propagate(self.settings["dynamics"]["dt"])
                self.t = self.t + self.settings["dynamics"]["dt"]
                # Check whether the KOV is breached
                if not self.log.kovBreach:
                    if self.kovType == "PRISM_CURV":
                        if ps.checkKovBreach(self.frm.relPosCurvRic, self.kovLim, "PRISM"):
                            self.log.kovBreach = True
                            self.log.tKovBreach = self.t
                    else:
                        if ps.checkKovBreach(self.frm.relPosRectRic, self.kovLim, self.kovType):
                            self.log.kovBreach = True
                            self.log.tKovBreach = self.t
            
            # Propagate FSW
            if self.settings["fsw"]["status"] == True and (self.t % self.settings["fsw"]["dt"] == 0):
                # Check whether measurement is available
                if (self.t > self.settings["fsw"]["firstMeasT"]) and \
                   (self.t % self.settings["fsw"]["measDt"] == 0):
                    measAvailable = True
                else:
                    measAvailable = False
                # Generate measurement at the current epoch (which has the previous epoch's attitude)
                # This assumes that the FSW has the correct measurement covariance
                if measAvailable:
                    self.calculateTruthMeas()
                    sensorMeas = meas.get(self.frm, self.fsw.nav.fltrMeasCov)
                    # Cycle FSW
                    # TODO: Currently hardcoding measurement type
                    self.fsw.cycle(self.frm.dcmInr2Los, measAvailable = True, meas = sensorMeas, measType = "ANGLES_RANGE")
                else:
                    self.fsw.cycle(self.frm.dcmInr2Los)
                
            # Compute tip and tilt angles
            if (self.settings["formation"]["measurements"] == True):
                self.attControl()
                self.calculateTruthMeas()
                
            # Log
            if self.settings["log"]["status"] == True and (self.t % self.settings["log"]["dt"] == 0):
                self.log.i += 1
                self.updateLog()
            
            self.checkStatus()
            
    def runFor(self, t):
        self.runUntil(self.t + t)
                
    def updateLog(self):
        
        # Times
        self.log.simTime[self.log.i] = self.t
        self.log.tJ2000[self.log.i]   =self.frm.chief.tJ2000
        
        # Ephemerides
        if (self.settings["formation"]["orbit"]["environments"] == True):
            self.log.sunPosEci[:,self.log.i] = self.frm.deputy.sun.r
            self.log.moonPosEci[:,self.log.i] = self.frm.deputy.moon.r
        
        # Vehicle Parameters
        self.log.posVehEci[:,self.log.i]      = self.frm.deputy.r
        self.log.velVehEci[:,self.log.i]      = self.frm.deputy.v
        self.log.accThrVehEci[:,self.log.i]   = self.frm.deputy.aCtrlInEci
        self.log.accThrVehRic[:,self.log.i]   = np.matmul(self.frm.dcmInr2Ric, self.frm.deputy.aCtrlInEci)
        self.log.dvTotVeh[self.log.i]       = self.frm.deputy.dvTot
        if (self.settings["formation"]["orbit"]["elements"] == True):
            self.log.oeVeh[:,self.log.i]          = self.frm.deputy.oe
            self.log.eeVeh[:,self.log.i]          = self.frm.deputy.ee
        if (self.settings["formation"]["orbit"]["environments"] == True):
            self.log.eclipseVeh[self.log.i]     = self.frm.deputy.inEclipse
        
        # RSO Paramaters
        self.log.posRsoEci[:,self.log.i]      = self.frm.chief.r
        self.log.velRsoEci[:,self.log.i]      = self.frm.chief.v
        self.log.accThrRsoEci[:,self.log.i]   = self.frm.chief.aCtrlInEci
        self.log.accThrRsoRic[:,self.log.i]   = np.matmul(self.frm.dcmInr2Ric, self.frm.chief.aCtrlInEci)
        self.log.dvTotRso[self.log.i]       = self.frm.chief.dvTot
        if (self.settings["formation"]["orbit"]["elements"] == True):
            self.log.oeRso[:,self.log.i]          = self.frm.chief.oe 
            self.log.eeRso[:,self.log.i]          = self.frm.chief.ee
        if (self.settings["formation"]["orbit"]["environments"] == True):
            self.log.eclipseRso[self.log.i]     = self.frm.chief.inEclipse
        
        # Relative Parameters
        self.log.relPosRectRic[:,self.log.i]  = self.frm.relPosRectRic
        self.log.relVelRectRic[:,self.log.i]  = self.frm.relVelRectRic
        self.log.relPosCurvRic[:,self.log.i]  = self.frm.relPosCurvRic
        self.log.relVelCurvRic[:,self.log.i]  = self.frm.relVelCurvRic
        self.log.qInrToRic[:,self.log.i]      = R.from_matrix(self.frm.dcmInr2Ric).as_quat()
        if (self.settings["formation"]["relStates"] == True):
            self.log.doe[:,self.log.i]            = self.frm.doe
            self.log.dee[:,self.log.i]            = self.frm.dee
            self.log.roe[:,self.log.i]            = self.frm.roe
            self.log.rectClroe[:,self.log.i]      = self.frm.rectClroe
            self.log.curvClroe[:,self.log.i]      = self.frm.curvClroe
        if (self.settings["formation"]["environments"] == True):
            self.log.losAngEarth[self.log.i] = self.frm.losEarthAng
            self.log.losAngSun[self.log.i]   = self.frm.losSunAng
            self.log.losAngMoon[self.log.i]  = self.frm.losMoonAng
            self.log.visibility[self.log.i]  = self.frm.visibilityAng
        if (self.settings["formation"]["measurements"] == True):
            self.log.measParams[:,self.log.i] = np.array((self.frm.rng, self.frm.rngRate, self.frm.az, self.frm.el))
            self.log.qRicToLos[:,self.log.i]  = R.from_matrix(self.frm.dcmRic2Los).as_quat()
            self.log.qInrToLos[:,self.log.i]  = R.from_matrix(self.frm.dcmInr2Los).as_quat()
        
        if self.settings["fsw"]["status"] == True:
            # Estimated States
            self.log.fswNavPosVehEci[:,self.log.i]      = self.fsw.nav.deputyPosInr
            self.log.fswNavVelVehEci[:,self.log.i]      = self.fsw.nav.deputyVelInr
            self.log.fswNavOeVeh[:,self.log.i]          = self.fsw.nav.deputyOrbEl
            self.log.fswNavPosRsoEci[:,self.log.i]      = self.fsw.nav.chiefPosInr
            self.log.fswNavVelRsoEci[:,self.log.i]      = self.fsw.nav.chiefVelInr
            self.log.fswNavOeRso[:,self.log.i]          = self.fsw.nav.chiefOrbEl
            self.log.fswNavRelPosRectRic[:,self.log.i]  = self.fsw.nav.relPosRectRic
            self.log.fswNavRelVelRectRic[:,self.log.i]  = self.fsw.nav.relVelRectRic
            self.log.fswNavRelPosCurvRic[:,self.log.i]  = self.fsw.nav.relPosCurvRic
            self.log.fswNavRelVelCurvRic[:,self.log.i]  = self.fsw.nav.relVelCurvRic
            self.log.fswNavDoe[:,self.log.i]            = self.fsw.nav.diffOrbEl
            self.log.fswNavDee[:,self.log.i]            = self.fsw.nav.diffEqEl
            self.log.fswNavRoe[:,self.log.i]            = self.fsw.nav.relOrbEl
            self.log.fswNavRectClroe[:,self.log.i]      = self.fsw.nav.rectClroe
            self.log.fswNavCurvClroe[:,self.log.i]      = self.fsw.nav.curvClroe
            # Filter Statuses
            self.log.fswNavFltrInit[self.log.i]       = self.fsw.nav.fltrInit
            self.log.fswNavFltrConverged[self.log.i]  = self.fsw.nav.fltrConverged
            self.log.fswNavFltrDiverged[self.log.i]   = self.fsw.nav.fltrDiverged
            self.log.fswNavFltrCorrupted[self.log.i]  = self.fsw.nav.fltrCorrupted
            self.log.fswNavFltrConsistent[self.log.i] = self.fsw.nav.fltrConsistent
            self.log.fswNavFltrUnderweight[self.log.i]= self.fsw.nav.fltrUnderweight
            # Filter Covariances
            self.log.fswNavCovVehEciDiag[:,self.log.i]  = np.diag(self.fsw.nav.fltr.deputyCovInr)
            self.log.fswNavCovVehEciDet[:,self.log.i]   = estimator.covDeterminant(self.fsw.nav.fltr.deputyCovInr)
            self.log.fswNavCovVehEciTrace[:,self.log.i] = estimator.covTrace(self.fsw.nav.fltr.deputyCovInr)
            self.log.fswNavCovVehEciFro[:,self.log.i]   = estimator.covFrobenius(self.fsw.nav.fltr.deputyCovInr)
            self.log.fswNavCovVehEciEig[:,self.log.i]   = estimator.covEig(self.fsw.nav.fltr.deputyCovInr)
            self.log.fswNavCovRsoEciDiag[:,self.log.i]  = np.diag(self.fsw.nav.fltr.chiefCovInr)
            self.log.fswNavCovRsoEciDet[:,self.log.i]   = estimator.covDeterminant(self.fsw.nav.fltr.chiefCovInr)
            self.log.fswNavCovRsoEciTrace[:,self.log.i] = estimator.covTrace(self.fsw.nav.fltr.chiefCovInr)
            self.log.fswNavCovRsoEciFro[:,self.log.i]   = estimator.covFrobenius(self.fsw.nav.fltr.chiefCovInr)
            self.log.fswNavCovRsoEciEig[:,self.log.i]   = estimator.covEig(self.fsw.nav.fltr.chiefCovInr)
            self.log.fswNavCovRelRicDiag[:,self.log.i]  = np.diag(self.fsw.nav.fltr.relCovRectRic)
            self.log.fswNavCovRelRicDet[:,self.log.i]   = estimator.covDeterminant(self.fsw.nav.fltr.relCovRectRic)
            self.log.fswNavCovRelRicTrace[:,self.log.i] = estimator.covTrace(self.fsw.nav.fltr.relCovRectRic)
            self.log.fswNavCovRelRicFro[:,self.log.i]   = estimator.covFrobenius(self.fsw.nav.fltr.relCovRectRic)
            self.log.fswNavCovRelRicEig[:,self.log.i]   = estimator.covEig(self.fsw.nav.fltr.relCovRectRic)
            self.log.fswNavVehSmaVar[self.log.i]        = self.fsw.nav.deputySmaVar
            self.log.fswNavRsoSmaVar[self.log.i]        = self.fsw.nav.chiefSmaVar
            # Measurement Parameters
            self.log.fswNavMeasType[self.log.i]       = self.fsw.nav.fltr.measType.value
            self.log.fswNavNumMeas[self.log.i]        = self.fsw.nav.fltr.numMeas
            self.log.fswNavTSinceLastMeas[self.log.i] = self.fsw.nav.fltr.tSinceLastMeas
            self.log.fswNavMeasRes[:,self.log.i]      = self.fsw.nav.fltr.measResidual
            # Errors
            self.log.fswNavPosVehEciErr[:,self.log.i]      = self.log.posVehEci[:,self.log.i] - self.log.fswNavPosVehEci[:,self.log.i]
            self.log.fswNavVelVehEciErr[:,self.log.i]      = self.log.velVehEci[:,self.log.i] - self.log.fswNavVelVehEci[:,self.log.i]
            self.log.fswNavPosRsoEciErr[:,self.log.i]      = self.log.posRsoEci[:,self.log.i] - self.log.fswNavPosRsoEci[:,self.log.i]
            self.log.fswNavVelRsoEciErr[:,self.log.i]      = self.log.velRsoEci[:,self.log.i] - self.log.fswNavVelRsoEci[:,self.log.i]
            self.log.fswNavRelPosRectRicErr[:,self.log.i]  = self.log.relPosRectRic[:,self.log.i] - self.log.fswNavRelPosRectRic[:,self.log.i]
            self.log.fswNavRelVelRectRicErr[:,self.log.i]  = self.log.relVelRectRic[:,self.log.i] - self.log.fswNavRelVelRectRic[:,self.log.i]
            self.log.fswNavRelPosCurvRicErr[:,self.log.i]  = self.log.relPosCurvRic[:,self.log.i] - self.log.fswNavRelPosCurvRic[:,self.log.i]
            self.log.fswNavRelVelCurvRicErr[:,self.log.i]  = self.log.relVelCurvRic[:,self.log.i] - self.log.fswNavRelVelCurvRic[:,self.log.i]
            self.log.fswNavDoeErr[:,self.log.i]            = self.log.doe[:,self.log.i] - self.log.fswNavDoe[:,self.log.i]
            self.log.fswNavDeeErr[:,self.log.i]            = self.log.dee[:,self.log.i] - self.log.fswNavDee[:,self.log.i]
            self.log.fswNavRoeErr[:,self.log.i]            = self.log.roe[:,self.log.i] - self.log.fswNavRoe[:,self.log.i]
            self.log.fswNavRectClroeErr[:,self.log.i]      = self.log.rectClroe[:,self.log.i] - self.log.fswNavRectClroe[:,self.log.i]
            self.log.fswNavCurvClroeErr[:,self.log.i]      = self.log.curvClroe[:,self.log.i] - self.log.fswNavCurvClroe[:,self.log.i]
            # Filter Consistency Metrics
            self.log.fswNavMeasNrmInvnSqr[self.log.i]  = self.fsw.nav.fltr.nis
            self.log.fswNavVehNrmEstErrSqr[self.log.i] = kalmanFilter.normEstErrSqr(
                np.concatenate([self.log.fswNavPosVehEciErr[:,self.log.i], self.log.fswNavVelVehEciErr[:,self.log.i]]), 
                self.fsw.nav.fltr.deputyCovInr)
            self.log.fswNavRsoNrmEstErrSqr[self.log.i] = kalmanFilter.normEstErrSqr(
                np.concatenate([self.log.fswNavPosRsoEciErr[:,self.log.i], self.log.fswNavVelRsoEciErr[:,self.log.i]]), 
                self.fsw.nav.fltr.chiefCovInr)
            self.log.fswNavRelNrmEstErrSqr[self.log.i] = kalmanFilter.normEstErrSqr(
                np.concatenate([self.log.fswNavRelPosRectRicErr[:,self.log.i], self.log.fswNavRelVelRectRicErr[:,self.log.i]]), 
                self.fsw.nav.fltr.relCovRectRic)
            
                
    
    def terminate(self):
        
        if self.status == True:
            self.status = False
            if not self.quiet:
                print("SIM:", self.settings["name"], "terminating successfully")
        else:
            print("SIM:", self.settings["name"], "failed!")
            print("SIM:", self.settings["name"], "terminating")
            
        if not self.quiet:
            endTime = time.time()
            elapsed_time = endTime - self.startTime
            print("SIM: Simulation completed in %.1f seconds" % elapsed_time)
            print("SIM: Realtime factor: %.2f" % (self.t/elapsed_time))
            print("-----------------------------------------------------")
            
    def impulsiveBurn(self, dvEci, sv = "Deputy", enablePert = True):
        """
        Executes impulsive burn
        """
        # Perturb Delta-V
        if enablePert:
            dvEciPert = pertVec(dvEci, self.burnPertAngDeg, self.burnPertMagPerc)
        else:
            dvEciPert = dvEci
        
        # Apply delta-v by moving the inertial velocity and incrementing the
        # accumulated delta-v
        if sv == "Deputy":
            self.frm.deputy.v       += dvEciPert
            self.frm.deputy.dvTot   += np.linalg.norm(dvEciPert)
        else:
            self.frm.chief.v        += dvEciPert
            self.frm.chief.dvTot    += np.linalg.norm(dvEciPert)  
            
    def calculateTruthMeas(self):
        # Calculate azimuth and elevation angles
        self.frm.az, self.frm.el = meas.calcAzEl(self.frm.chief.r, self.frm.deputy.r, self.frm.dcmInr2Los)
        
    def attControl(self):
        # Update truth LOS frames
        if self.settings["fsw"]["status"] == True:
            # Assuming perfect control, use the guidance attitudes
            self.frm.dcmRic2Los = self.fsw.guid.dcmRic2Los
            self.frm.dcmInr2Los = self.fsw.guid.dcmInr2Los 
        else:
            self.frm.idealLosFrames()
            
    
def pertVec(v, sigmaDir, sigmaMag):
    """
    Randomly perturbs vector. Assumes Gaussian perturbation distributions.
    """
    if sigmaMag > 0.0:
        v = v + sigmaMag * v * np.random.normal(0,1) # Magnitude perturbation as ratio
    
    if sigmaDir > 0.0:
        angPert = np.random.normal(0.0, sigmaDir) # Angle perturbation in degrees
        randVec = np.random.rand(3,)
        rotVec = np.cross(v, randVec) # Forces an orthogonal rotation vector
        rotVec = rotVec / np.linalg.norm(rotVec) # Normalize
        r = R.from_rotvec(angPert * rotVec, degrees=True)   
        return r.apply(v)
    else:
        return v
    
    
    
    
    
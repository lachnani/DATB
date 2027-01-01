# -*- coding: utf-8 -*-
"""
Created on Thu Mar 20 18:33:02 2025

@author: Hakim Lachnani
"""

import os

import yaml
from tkinter import filedialog
import ntpath
import numpy as np

from dynamics import formation
from dynamics import orbit as orb
from guidance import wptTbl as wt
from navigation import estimator

import flightSoftware

def loadFile(promptStr = ''):
    print("Choose " + promptStr + " yaml file")
    file_path = filedialog.askopenfilename(defaultextension = '.yaml',
                                           initialdir = os.getcwd())
    file = ntpath.basename(file_path)[:-5]
    with open(file_path) as stream:
        try:
            return yaml.safe_load(stream), file
        except yaml.YAMLError as exc:
            print(exc)
            
def unpackFrm(frm, stateType, frame):
    if stateType.upper() == 'CLROE' and frame.upper() == 'RECT':
        return frm.rectClroe
    elif stateType.upper() == 'CLROE' and frame.upper() == 'CURV':
        return frm.curvClroe
    elif stateType.upper() == 'DOE':
        return frm.doe
    elif stateType.upper() == 'DEE':
        return frm.dee
    elif stateType.upper() == 'ROE':
        return frm.roe
    else:
        raise ValueError("Invalid formation type; unable to unpack!")
        
def unpackPos(frm, frame):
    if frame.upper() == 'RECT':
        return frm.relPosRectRic
    elif frame.upper() == 'CURV':
        return frm.relPosCurvRic
    else:
        raise ValueError("Invalid frame type; unable to unpack!")

def unpackClroe(stateDict):
    return np.array([
        stateDict["A0"],
        np.deg2rad(stateDict["alpha"]),
        stateDict["xOff"],
        stateDict["yOff"],
        stateDict["B0"],
        np.deg2rad(stateDict["beta"])])

def unpackKepEl(stateDict):
    return np.array([
        stateDict["a"],
        stateDict["e"],
        np.deg2rad(stateDict["i"]),
        np.deg2rad(stateDict["RAAN"]),
        np.deg2rad(stateDict["argP"]),
        np.deg2rad(stateDict["M"])])

def unpackDoe(stateDict):
    return np.array([
        stateDict["da"],
        stateDict["de"],
        np.deg2rad(stateDict["di"]),
        np.deg2rad(stateDict["dRAAN"]),
        np.deg2rad(stateDict["dargP"]),
        np.deg2rad(stateDict["dM"])])

def unpackRelPosVel(stateDict):
    return np.array([
        stateDict["relPosR"],
        stateDict["relPosI"],
        stateDict["relPosC"],
        stateDict["relVelR"],
        stateDict["relVelI"],
        stateDict["relVelC"]])

def parseFormation(yaml):
    """
    Parse Formation yaml file

    Parameters
    ----------
    yaml : dictionary from yaml

    Returns
    -------
    formation object

    """
    
    chief = 0
    deputy = 0
    relState = 0

    # Define the anchor
    if ((yaml["frmType"] == "FORMATION_CHIEF_ANCHOR") or
        (yaml["frmType"] == "FORMATION_DUAL_ABS")):
        # Define the chief
        if yaml["chief"]["stateType"] == "STATE_KEPEL":
            chief = orb.Orbit(
                yaml["epoch"], 
                unpackKepEl(yaml["chief"]["state"]),
                stateType = yaml["chief"]["stateType"],
                pert = yaml["pert"])
            
    if ((yaml["frmType"] == "FORMATION_DEPUTY_ANCHOR") or
        (yaml["frmType"] == "FORMATION_DUAL_ABS")):
        # Define the deputy
        if yaml["deputy"]["stateType"] == "STATE_KEPEL":
            deputy = orb.Orbit(
                yaml["epoch"], 
                unpackKepEl(yaml["deputy"]["state"]),
                stateType = yaml["deputy"]["stateType"],
                pert = yaml["pert"]) 
            
    if ((yaml["frmType"] == "FORMATION_CHIEF_ANCHOR") or
        (yaml["frmType"] == "FORMATION_DEPUTY_ANCHOR")):
        # Define the relative state
        if yaml["relStateType"] == "RELSTATE_DOE":
            relState = unpackDoe(yaml["relState"]["state"])
        if ((yaml["relStateType"] == "RELSTATE_RECT_CLROE") or 
            (yaml["relStateType"] == "RELSTATE_CURV_CLROE")):
            relState = unpackClroe(yaml["relState"]["state"])
        if ((yaml["relStateType"] == "RELSTATE_RECTRIC") or 
            (yaml["relStateType"] == "RELSTATE_CURVRIC")):
            relState = unpackRelPosVel(yaml["relState"]["state"])
            
    return formation.Formation(
        chief, 
        deputy, 
        relState,
        yaml["frmType"],
        yaml["relStateType"],
        yaml["pert"])

def parseWptTbl(yaml, formation = None):
    """
    Parse Waypoint Plan yaml file

    Parameters
    ----------
    yaml : dictionary from yaml
    formation

    Returns
    -------
    wptTbl object

    """
    wptTbl = wt.waypointTable()
    
    for ii in range(yaml["numWptGen"]):
        wptGenStr = "wptGen" + str(ii+1)
        wptGen = yaml[wptGenStr]
        
        generator = wptGen["generator"]
        if generator["type"] == "CLROE":
            wptTbl.genClroeWpts(
                unpackClroe(generator["L"]),
                generator["meanMotion"],
                wptGen["startTime"],
                wptGen["endTime"],
                wptGen["numWpts"])
            
            if yaml["relStateNatural"] and ii == 0:
                # Replace the formation deputy position with the natural path.
                # Assume curvilinear for long-range accuracy
                formation = formation.Formation(
                    formation.chief, 
                    formation.deputy, 
                    unpackClroe(generator["L"]),
                    "FORMATION_CHIEF_ANCHOR",
                    "RELSTATE_CURV_CLROE",
                    formation.chief.pert)
            
    return wptTbl, formation

def parseFlightSoftwareInit(epoch, yaml):
    """
    Parse FSW initialization yaml file

    Parameters
    ----------
    epoch : j2000 epoch
    yaml : dictionary from yaml

    Returns
    -------
    flightSoftware object

    """
            
    return flightSoftware.Main(
        epoch, yaml['dt'], 
        yaml['bufferDepth'],
        yaml['fswCycPerCtrlCyc'])

def parseFlightSoftware(frm, fsw, yaml, 
                        initErr = False,
                        deputyStateErr = np.zeros(6,), chiefStateErr = np.zeros(6,)
                        ):
    """
    Parse FSW yaml file

    Parameters
    ----------
    frm : formation class
    fsw : main FSW class
    yaml : dictionary from yaml

    Returns
    -------
    flightSoftware object

    """
            
    # Navigation
    nav = yaml['navigation']
    if nav['status'] == True:
        # Configure filter settings
        fsw.nav.configureFilter(
            np.diag([nav['deputyProcNoise']['R'],nav['deputyProcNoise']['I'],nav['deputyProcNoise']['C']]), 
            np.diag([nav['chiefProcNoise']['R'],nav['chiefProcNoise']['I'],nav['chiefProcNoise']['C']]), 
            np.diag([nav['relProcNoise']['R'],nav['relProcNoise']['I'],nav['relProcNoise']['C']]),
            np.array([nav['dvVar']['sf'],nav['dvVar']['q'],nav['dvVar']['p']]), 
            np.diag([nav['measCov']['az'],nav['measCov']['el'],nav['measCov']['rng'],nav['measCov']['rngRate']]),
            nav['pert'],
            nav['pert'],
            nav['underweight']['alpha'],
            nav['underweight']['beta'])
        # Initial Covariance
        deputyCovInit = estimator.initCovFromRic(
            np.array([nav['deputyCov']['R'], nav['deputyCov']['I'], nav['deputyCov']['C'],
                      nav['deputyCov']['Rv'],nav['deputyCov']['Iv'],nav['deputyCov']['Cv']]), 
            frm.deputy.r, 
            frm.deputy.v)
        chiefCovInit = estimator.initCovFromRic(
            np.array([nav['chiefCov']['R'], nav['chiefCov']['I'], nav['chiefCov']['C'],
                      nav['chiefCov']['Rv'],nav['chiefCov']['Iv'],nav['chiefCov']['Cv']]), 
            frm.chief.r, 
            frm.chief.v)
        # Initial State Error
        if initErr:
            deputyStateErr = np.random.multivariate_normal(np.zeros(6,),deputyCovInit)
            chiefStateErr = np.random.multivariate_normal(np.zeros(6,),chiefCovInit)
        # Line of sight frame
        dcmRic2Los, dcmInr2Los = formation.losFrames(frm.relPosRectRic, frm.dcmInr2Ric)
        # Initialize Filter
        fsw.nav.initFilter(
            nav['filterType'],
            dcmInr2Los,
            frm.deputy.r + deputyStateErr[0:3], 
            frm.deputy.v + deputyStateErr[3:6], 
            deputyCovInit, 
            frm.chief.r + chiefStateErr[0:3], 
            frm.chief.v + chiefStateErr[3:6], 
            chiefCovInit)
        # Sync states
        fsw.nav.sync()
        
    # Guidance
    guid = yaml['guidance']
    if guid['status'] == True:
        # Initialize guidance with current formation
        if guid['mode'].upper() == 'FORMATION_MAINTENANCE':
            fsw.guid.setDesiredFormation(
                unpackFrm(frm,guid['stateType'],guid['frame']), 
                guid['stateType'], 
                guid['frame'])
        elif guid['mode'].upper() == 'POSITION_MAINTENANCE':
            fsw.guid.setDesiredPosition(
                unpackPos(frm,guid['frame']),
                guid['frame'])
    fsw.guid.cycle(fsw.tJ2000, fsw.nav)
    
    # Control
    ctrl = yaml['control']
    if ctrl['status'] == True:
        # Set the pos/vel and element-based feedback control laws
        fsw.ctrl.setFeedbackCtrlLaw(
            'POSVEL', 
            ctrl['posvel']['type'], 
            ctrl['posvel']['params'])
        fsw.ctrl.setFeedbackCtrlLaw(
            guid['stateType'], 
            ctrl['el']['type'], 
            ctrl['el']['params'])    
    
    return fsw
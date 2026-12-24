# -*- coding: utf-8 -*-
"""
Created on Thu Dec 24 12:12:37 2026

@author: Hakim Lachnani
"""

import numpy as np
from scipy.optimize import root_scalar

from mathematics import mathematicsUtils as mu

def glideslope(tStart, tEnd, relPosStart, relPosEnd, numWpts, relVelEndMag,
               direction = "APPROACH"):
    """
    Generates glideslope trajectory of waypoints from one point to another. Can
    be configured for either approach or departure. Positional spacing of 
    waypoints yields an exponential approach or departure. This keeps relative
    velocities small around the chief.
    
    Follows Hablani et. al, "Guidance and Relative Navigation for Autonomous
    Rendezvous in a Circular Orbit" (2002)

    Parameters
    ----------
    tStart : double
        start time.
    tEnd : double
        end time.
    relPosStart : 3x1 double
        starting relative position.
    relPosEnd : 3x1
        ending relative position.
    numWpts : int
        number of waypoints.
    relVelEndMag : double
        ending relative velocity.
    direction : string, optional
        glideslope direction. The default is "APPROACH". Alternative is 
        "DEPARTURE"

    Returns
    -------
    wptTimes : numWpts double
        waypoint times.
    wptPos : 3 x numWpts double
        waypoint positions.

    """
    
    # Transfer time
    tTransfer = tEnd - tStart
    
    # Waypoint times
    wptTimes = np.linspace(tStart, tEnd, numWpts)
    
    if direction.upper() == "APPROACH":
        # Determine the transfer path vector rho
        # rho is defined from the final position to the initial position
        rho = relPosStart - relPosEnd
        rhoDir, rhoMag = mu.unitVec(rho)
        
        # Solve for the initial approach velocity
        if relVelEndMag < 0:
            f = lambda x: (rhoMag/(x - relVelEndMag))*np.log(relVelEndMag/x) - tTransfer
            relVelStartMag = root_scalar(f, x0 = relVelEndMag)
        else:
            raise ValueError("relVelEndMag must be less than zero.")
               
        # Solve for the rho-relative position magnitudes as the waypoint times
        a = (relVelStartMag - relVelEndMag)/rhoMag # Hablani Eq. (13)
        wptRhoMags = rhoMag*np.exp(a*wptTimes) + (relVelEndMag/a)*(np.exp(a*wptTimes) - 1)
    
    elif direction.upper() == "DEPARTURE":
        # Determine the transfer path vector rho
        # rho is defined from the initial position to the final position
        rho = relPosEnd - relPosStart
        rhoDir, rhoMag = mu.unitVec(rho)
        
        # Solve for the initial approach velocity
        if relVelEndMag > 0:
            f = lambda x: (rhoMag/(relVelEndMag - x))*np.log(relVelEndMag/x) - tTransfer
            relVelStartMag = root_scalar(f, x0 = relVelEndMag)
        else:
            raise ValueError("relVelEndMag must be less than zero.")
               
        # Solve for the rho-relative position magnitudes as the waypoint times
        a = (relVelEndMag - relVelStartMag)/rhoMag # Hablani Eq. (22)
        wptRhoMags = (relVelStartMag/a)*(np.exp(a*wptTimes) - 1)
    
        
    # Solve for the waypoint positions
    wptPos = relPosEnd + wptRhoMags * rhoDir

    # Return waypoint times and positions
    return wptTimes, wptPos
    
    
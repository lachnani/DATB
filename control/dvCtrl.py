# -*- coding: utf-8 -*-
"""
Created on Tue Dec 29 09:53:00 2026

@author: Hakim Lachnani
"""

import numpy as np
from mathematics import mathematicsUtils as mu

def limitDv(dv, accMax, tCyc, cycPerCtrl):
    """
    Returns a limited acceleration given a DV command.

    Parameters
    ----------
    dv : 3, double
        Delta-V vector.
    accMax : double
        acceleration limit.
    tCyc : int
        cycle time.
    cycPerCtrl : int
        FSW cycles per control cycle.

    Returns
    -------
    acc : 3, double
        acceleration vector.
    cycDv: int
        number of cycles for burn.

    """    
    # Check whether acceleration can be achieved with an impulsive burn
    acc = dv/tCyc
    accDir, accMag = mu.unitVec(acc)
    if accMag <= accMax:
        # Yes, perform single cycle burn
        return acc, 1
    else:
        # No, spread burn out.
        # Check the number of cycles assuming the max acceleration.
        cycDv = np.ceil(accMag/accMax)
        acc = dv/tCyc/cycDv
        return acc, cycDv
    
def accFrame(acc, frame, dcmInr2Ric):
    """
    Returns ric and inertial accelerations given a frame.
    
    """
    if frame != 'INR':
        return mu.rotateVec(dcmInr2Ric, acc), acc
    else:
        return acc, mu.rotateVec(dcmInr2Ric.T, acc)            
            
def limitAcc(acc, accMin, accMax):
    """
    Bounds acceleration to a range. Drops to zero if below minimum.
    
    """
    accDir, accMag = mu.unitVec(acc)
    if accMag > accMax:
        return accMax*accDir
    elif accMag < accMin:
        return np.zeros(3,)



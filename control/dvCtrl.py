# -*- coding: utf-8 -*-
"""
Created on Tue Dec 29 09:53:00 2026

@author: Hakim Lachnani
"""

import numpy as np
from numpy import linalg as la

def limitAcc(dv, accLim, tCyc, cycPerCtrl):
    """
    Returns a limited acceleration given a DV command

    Parameters
    ----------
    dv : 3, double
        Delta-V vector.
    accLim : double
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
    if la.norm(acc) <= accLim:
        # Yes, perform single cycle burn
        return acc, 1
    else:
        # No, spread burn out.
        # Check whether acceleration can be achieved over the entire control
        # cycle
        acc = dv/tCyc/cycPerCtrl
        accMag = la.norm(acc)
        if accMag > accLim:
            # The acceleration limit is too low to perform this burn
            # Do the best we can
            return accLim*acc/accMag, cycPerCtrl
        else:
            # The burn can be performed, but must be spread over some number of 
            # cycles
            cycDv = np.ceil(dv/tCyc/accMag)
            acc = dv/tCyc/cycDv
            return acc, cycDv
            
    
    


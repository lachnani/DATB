# -*- coding: utf-8 -*-
"""
Created on Sun Oct 25 10:50:54 2026

@author: Hakim Lachnani
"""

import numpy as np
from numpy import linalg as la

def abaT(a, b):
    # a * b * a^T
    return np.matmul(a,np.matmul(b,np.transpose(a))) 

def rotateVec(dcm, v):
    return dcm @ v

def rotateMat(dcm, M):
    return abaT(dcm, M)

def vecMag(v):
    return la.norm(v)

def unitVec(v):
    vMag = vecMag(v)
    return v/vMag, vMag

def zeroVec(n = 3):
    return np.zeros(n,)

def wrapIntervalTo2Pi(interval):
    interval = np.sort(interval)
    if interval[0] < 0 and interval[1] < 0:
        interval += 2*np.pi
    return interval

def mirrorIntervalToPi(interval):
    # Mirrors angular interval relative to pi
    dPi = np.pi - interval
    return np.sort(np.pi + dPi)

def intervalIntersection(a,b):
    # Computes the intersection of two intervals 
    return np.array([max(a[0],b[0]),min([a[1],b[1]])])
          
def checkIntervalIntersection(a,b):
    # Checks for the intersection of two intervals 
    if b[0] > a[1] or a[0] > b[1]:
        return False
    else:
        return True
    
def arrayRad2Deg(a, rowIdx):
    # Converts the relevant rows to degrees
    r, c = a.shape()
    
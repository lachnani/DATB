# -*- coding: utf-8 -*-
"""
Created on Sat Jun 20 08:43:04 2026

@author: Hakim Lachnani
"""

import numpy as np
from scipy.linalg import solve_continuous_are, solve

"""
Pos/Vel control drives the relative RIC state to the guidance trajectory. 

The controllers are implemented as classes with the 'controlLaw' method.

dr is the position guidance error (r - rDes) and dv is the velocity 
guidance error (v - vDes).

"""

class pd:
    """
    Proportional-Derivative controller
    u = - (Kp*dr + Kd*dv)
    """
    
    def __init__(
            self,
            Kp, Kd, # Gain matrices
            ):      
        self.configure(Kp, Kd)
        
    def configure(self, Kp, Kd):
        self.Kp = Kp
        self.Kd = Kd
        
    def controlLaw(self, dr, dv):
        return -(self.Kp@dr + self.Kd@dv)
        

class lqr:
    """
    Linear Quadratic Regulator
    u = -K*dx
    
    The LQR controller is defined using state space matrices A and B as well
    as LQR weights Q and R
    """
    
    def __init__(
            self,
            A, B, # State Space model matrices
            Q, R  # Quadratic Gain Matrices
            ):      
        self.configure(A, B, Q, R)
        
    def configure(self, A, B, Q, R):
        # 1. Solve the Continuous-Time Algebraic Riccati Equation for P
        P = solve_continuous_are(A, B, Q, R)
        
        # 2. Compute optimal gain K = R^-1 B^T P (using solve instead of explicit inv)
        self.K = solve(R, B.T @ P)
        
        # 3. Verify closed-loop eigenvalues (all real parts should be < 0)
        closed_loop_poles = np.linalg.eigvals(A - B @ self.K)
        if any(closed_loop_poles) >= 0:
            raise ValueError("LQR Controller misconfigured!")
        
    def controlLaw(self, dr, dv):
        return -self.K@np.concatenate([dr,dv])
    

class smc:
    """
    Sliding Mode Controller
    u = f(rDes,vDes) - f(r,v) - K*dv - (1/(1-k))*(a*norm(d)+b0)*sat(z,e)
    where:
        f is the nonlinear dynamics function
        K is the derivative gain which defines the sliding manifold
        k, a, d, and b0 discribe the distrurbances
        z = dv + K*dr defines the sliding manifold
        e defines the range of the saturation function
    
    The SMC is a robust non-linear controller adapted to the relative motion
    problem by Rogers in "Optimization-Based Guidance For Satellite Relative
    Motion". The particular implementation in this code is documented in
    
    """
    
    def __init__(
            self,
            f, # Nonlinear dynamics function
            K, # Gain
            k, a, d, b0, # Disturbance parameters
            e # Saturation parameters
            ):      
        self.configure(f, K, k, a, d, b0, e)
        
    def configure(self, f, K, k, a, d, b0, e):
        self.f = f
        self.K = K
        self.k = k
        self.a = a
        self.dMag = np.linalg.norm(d)
        self.b0 = b0
        self.e = e
        
    def controlLaw(self, dr, dv, 
                   r = np.zeros(3,), v = np.zeros(3,),
                   rDes = np.zeros(3,), vDes = np.zeros(3,)):
        # Distance to sliding manifold
        z = dv + self.K@dr
        # Check for no feedforward 
        if np.all(r == rDes) and np.all(v == vDes):
            # Do not compute feedforward 
            return - self.K*dv \
                - (1/(1-self.k))*(self.a*self.dMag+self.b0)*sat(z,self.e)
        else:
            # Full SMC
            return self.f(rDes,vDes) \
                - self.f(r,v) \
                - self.K*dv \
                - (1/(1-self.k))*(self.a*self.dMag+self.b0)*sat(z,self.e)

    
def sat(z, e):
    """ Saturation function of width e """
    zs = np.sign(z)
    iScale = np.abs(z) < e
    zs[iScale] = z[iScale]/e
    return zs
        
    


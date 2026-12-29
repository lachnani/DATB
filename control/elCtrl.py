# -*- coding: utf-8 -*-
"""
Created on Sun Dec 20 16:55:14 2026

@author: Hakim Lachnani
"""

import numpy as np
from scipy.linalg import solve_continuous_are, solve

"""
Element control drives the element state to the guidance trajectory. Elements
may be differential orbit elements, relative orbit elements, or linearized
relative orbit elements

The controllers are implemented as classes with the 'controlLaw' method.

"""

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
        
    def controlLaw(self, de):
        return -self.K@de
    
class pseudoInverse:
    """
    Pseudo-Inverse Control Law
    u = -(B^T*B)^-1*B^T*K*dx
    
    This is to be used with otherwise invariant element sets where A = 0
    """
    
    def __init__(
            self,
            B, # State Space input matrix
            K  # Gain matrix
            ):      
        self.configure(B, K)
        
    def configure(self, B, K):
        self.B = B
        self.K = K
        
    def controlLaw(self, de):
        return -np.linalg.inv(self.B.T@self.B)@self.B.T@self.K@de

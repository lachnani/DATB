# -*- coding: utf-8 -*-
"""
Created on Sun Mar 23 22:04:28 2025

@author: Hakim Lachnani
"""

import matplotlib.pyplot as plt
import numpy as np

from plotting import plotGeneric as pg 

def visAll(log, path, tag, settings):
    """
    Plot all available plots and animations

    """
    plotAll(log, path, tag, settings)
    
def plotAll(log, path, tag, settings):
    """
    Plot all available plots

    """
    # Guidance modes plots
    
    # Guidance trajectory plots
    RicProj_Plot(log, path, tag)
    Ric_Plot(log, path, tag)
    RicErr_Plot(log, path, tag)
    Frm_Plot(log, path, tag)
    FrmErr_Plot(log, path, tag)
    # Waypoint following plots

    
def RicProj_Plot(log, path, tag):
    """
    2D RIC plots

    """
    
    # TODO: Update to plot truth and nav in the correct RIC frame
    
    fig_ricProj_plt = plt.figure()
    plt.suptitle('Relative Trajectory in RIC')
    
    ax1 = plt.subplot(212)
    origin = ax1.scatter(0, 0, color='b', linewidths = 3)
    ax1.plot(log.relPosRectRic[1,:], log.relPosRectRic[0,:], color='r', label='Truth')[0]
    ax1.scatter(log.relPosRectRic[1,log.i], log.relPosRectRic[0,log.i], color='r')
    ax1.plot(log.fswNavRelPosRectRic[1,:], log.fswNavRelPosRectRic[0,:], linestyle='--', color='k', label='Nav')[0]
    ax1.scatter(log.fswNavRelPosRectRic[1,log.i], log.fswNavRelPosRectRic[0,log.i], color='k')
    ax1.plot(log.fswGuidRelPos[1,:], log.fswGuidRelPos[0,:], linestyle='-.', color='m', label='Guid')[0]
    ax1.scatter(log.fswGuidRelPos[1,log.i], log.fswGuidRelPos[0,log.i], color='m')
    ax1.set_xlabel("In-Track [km]")
    ax1.set_ylabel("Radial [km]")
    ax1.set_aspect('equal', adjustable='datalim')
    ax1.legend()
    plt.grid()
    plt.gca().invert_xaxis()
    
    ax2 = plt.subplot(221)
    origin = ax2.scatter(0, 0, color='b', linewidths = 3)
    ax2.plot(log.relPosRectRic[1,:], log.relPosRectRic[2,:], color='r', label='Truth')[0]
    ax2.scatter(log.relPosRectRic[1,log.i], log.relPosRectRic[2,log.i], color='r')
    ax2.plot(log.relPosRectRic[1,:], log.fswNavRelPosRectRic[2,:], linestyle='--', color='k', label='Nav')[0]
    ax2.scatter(log.relPosRectRic[1,log.i], log.fswNavRelPosRectRic[2,log.i], color='k')
    ax2.plot(log.fswGuidRelPos[1,:], log.fswGuidRelPos[2,:], linestyle='-.', color='m', label='Guid')[0]
    ax2.scatter(log.fswGuidRelPos[1,log.i], log.fswGuidRelPos[2,log.i], color='m')
    ax2.set_xlabel("In-Track [km]")
    ax2.set_ylabel("Cross-Track [km]")
    ax2.set_aspect('equal', adjustable='datalim')
    ax2.legend()
    plt.grid()
    plt.gca().invert_xaxis()
    
    ax3 = plt.subplot(222)
    origin = ax3.scatter(0, 0, color='b', linewidths = 3)
    ax3.plot(log.relPosRectRic[0,:], log.relPosRectRic[2,:], color='r', label='Truth')[0]
    ax3.scatter(log.relPosRectRic[0,log.i], log.relPosRectRic[2,log.i], color='r')
    ax3.plot(log.relPosRectRic[0,:], log.fswNavRelPosRectRic[2,:], linestyle='--', color='k', label='Nav')[0]
    ax3.scatter(log.relPosRectRic[0,log.i], log.fswNavRelPosRectRic[2,log.i], color='k')
    ax3.plot(log.fswGuidRelPos[0,:], log.fswGuidRelPos[2,:], linestyle='-.', color='m', label='Guid')[0]
    ax3.scatter(log.fswGuidRelPos[0,log.i], log.fswGuidRelPos[2,log.i], color='m')
    ax3.set_xlabel("Radial [km]")
    ax3.set_ylabel("Cross-Track [km]")
    ax3.set_aspect('equal', adjustable='datalim')
    ax3.legend()
    plt.grid()
    
    fig_ricProj_plt.tight_layout()
    
    fullFigPath = path + r"\ricProj_" + tag + r".png"
    plt.savefig(fullFigPath)
 
def Ric_Plot(log, path, tag):
    """
    RIC position and velocity guidance path

    """
    pg.plotComparison(
        3, 2,
        log.simTime, 
        [log.relPosRectRic,log.fswNavRelPosRectRic,log.fswGuidRelPos], 
        pg.line_guidComp, 
        pg.ax_pos3, 
        pg.title_ric, 
        path + r"\ricPos_" + tag + r".png",
        suptitle='RIC Position Guidance')
    
    pg.plotComparison(
        3, 2,
        log.simTime, 
        [log.relVelRectRic,log.fswNavRelVelRectRic,log.fswGuidRelVel], 
        pg.line_guidComp, 
        pg.ax_vel3, 
        pg.title_ric, 
        path + r"\ricVel_" + tag + r".png",
        suptitle='RIC Velocity Guidance')
    """
    2D Curvilinear RIC plots

    """
    
    fig_curvRicProj_plt = plt.figure()
    plt.suptitle('Relative Trajectory in RIC')
    
    ax1 = plt.subplot(212)
    origin = ax1.scatter(0, 0, color='b', linewidths = 3)
    ax1.plot(log.relPosCurvRic[1,:], log.relPosCurvRic[0,:], color='r', label='Truth')[0]
    ax1.scatter(log.relPosCurvRic[1,log.i], log.relPosCurvRic[0,log.i], color='r')
    ax1.plot(log.relPosCurvRic[1,:], log.fswNavRelPosCurvRic[0,:], linestyle='--', color='k', label='Nav')[0]
    ax1.scatter(log.relPosCurvRic[1,log.i], log.fswNavRelPosCurvRic[0,log.i], color='k')
    ax1.set_xlabel("Curvilinear In-Track [km]")
    ax1.set_ylabel("Radial [km]")
    ax1.set_aspect('equal', adjustable='datalim')
    ax1.legend()
    plt.grid()
    plt.gca().invert_xaxis()
    
    ax2 = plt.subplot(221)
    origin = ax2.scatter(0, 0, color='b', linewidths = 3)
    ax2.plot(log.relPosCurvRic[1,:], log.relPosCurvRic[2,:], color='r', label='Truth')[0]
    ax2.scatter(log.relPosCurvRic[1,log.i], log.relPosCurvRic[2,log.i], color='r')
    ax2.plot(log.relPosCurvRic[1,:], log.fswNavRelPosCurvRic[2,:], linestyle='--', color='k', label='Nav')[0]
    ax2.scatter(log.relPosCurvRic[1,log.i], log.fswNavRelPosCurvRic[2,log.i], color='k')
    ax2.set_xlabel("Curvilinear In-Track [km]")
    ax2.set_ylabel("Curvilinear Cross-Track [km]")
    ax2.set_aspect('equal', adjustable='datalim')
    ax2.legend()
    plt.grid()
    plt.gca().invert_xaxis()
    
    ax3 = plt.subplot(222)
    origin = ax3.scatter(0, 0, color='b', linewidths = 3)
    ax3.plot(log.relPosCurvRic[0,:], log.relPosCurvRic[2,:], color='r', label='Truth')[0]
    ax3.scatter(log.relPosCurvRic[0,log.i], log.relPosCurvRic[2,log.i], color='r')
    ax3.plot(log.relPosCurvRic[0,:], log.fswNavRelPosCurvRic[2,:], linestyle='--', color='k', label='Nav')[0]
    ax3.scatter(log.relPosCurvRic[0,log.i], log.fswNavRelPosCurvRic[2,log.i], color='k')
    ax3.set_xlabel("Radial [km]")
    ax3.set_ylabel("Curvilinear Cross-Track [km]")
    ax3.set_aspect('equal', adjustable='datalim')
    ax3.legend()
    plt.grid()
    
    fig_curvRicProj_plt.tight_layout()
    
    fullFigPath = path + r"\curvRicProj_" + tag + r".png"
    plt.savefig(fullFigPath)
    
def RicErr_Plot(log, path, tag):
    """
    RIC position and velocity errors

    """
    pg.plotStack(
        log.simTime, 
        [log.fswGuidRelPosErr,log.fswGuidRelVelErr], 
        [pg.line_ric,pg.line_ric], 
        pg.ax_posVel, 
        ['RIC Position Guidance Error','RIC Velocity Guidance Error'], 
        path + r"\ricErr_" + tag + r".png")
    
def Frm_Plot(log, path, tag):
    """
    Formation plot

    """
    pg.plotComparison(
        3, 2,
        log.simTime, 
        [log.rectClroe,log.fswNavRectClroe,log.fswGuidFrm], 
        pg.line_guidComp, 
        pg.ax_oe, 
        pg.title_oe, 
        path + r"\frm_" + tag + r".png",
        suptitle='Formation')
    """
    Curvilinear RIC position and velocities

    """
    pg.plotStack(
        log.simTime, 
        [log.fswNavRelPosCurvRicErr,log.fswNavRelVelCurvRicErr], 
        [pg.line_ric,pg.line_ric], 
        pg.ax_posVel, 
        ['Relative Curvilinear RIC Position Error','Relative Curvilinear RIC Velocity Error'], 
        path + r"\curvRicErr_" + tag + r".png")    
    
def FrmErr_Plot(log, path, tag):
    """
    Formation error plots

    """
    # TODO: Select the correct axes labels and titles based on frm type 
    
    pg.plotThreeByTwo(
        log.simTime, 
        log.fswGuidFrmErr, 
        pg.ax_doe, 
        pg.title_doe, 
        path + r"\frmErr_" + tag + r".png",
        suptitle='Formation Guidance Errors')
    

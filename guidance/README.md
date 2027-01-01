# Guidance

The DATB Guidance module contains models and guidance tools to determine desired relative states. It also contains tools for planning RPO missions. The include waypoint table generation and optimization, as well as passive safety tools.

## Linearized Models

Linearized models of relative motion are contained in linearizedModels.py. Models include:

* HCW (Hill-Clohessy-Wiltshire)
* CLROE (Circular Linearized Relative Orbit Elements)
* YA (Yamanaka-Ankersen)
* GA (Gim-Alfriend)
* sGA (Simplified Gim-Alfriend)
* doe (differential orbit elements)
* dee (differential equinoctial elements)
* dAmico (D'Amico relative orbit elements)
* dAmico2 (D'Amico relative orbit elements plus drag)
* ELROE (Elliptical Linearized Relative Orbit Elements)

Each model is an independent class which may have unique attributes. All model classes possess the following methods:

* A: state matrix A from the dynamics equation xDot = A*x + B*u
* B: input matrix B from the dynamics equation xDot = A*x + B*u
* Phi: state transition matrix
* prop: propagates state

## Waypoint Guidance

Tools for guidance between position defined waypoints are contained in wptGuidance.py. Functions include:

* twoImpulseBurn: RIC frame burn vectors for two-impulse rendezvous
* wptBurn: RIC frame burn vector for targeting a position waypoint
* wptBurnTable: computes a series of waypoint burns for a waypoint table

## Waypoint Table

The waypoint table class in contained in wptTbl.py. Waypoint table attributes are:

* numWpts: number of waypoints in the table
* t: time of waypoints in the table
* relPosRic: RIC frame relative position of the waypoints

The basic methods of the class are appendWpts() for adding waypoints to the table and increment() for incrementing the table and removing the first (now passed) waypoint. There are also several methods which simplify waypoint generation:

* genClroeWpts: generates waypoints along natural trajectory defined by CLROEs
* genRptWpts: generates repeated waypoints
* genFmcWpts: generates forced motion circumnavigation (FMC) waypoints

## Passive Safety

passiveSafety.py contains functions and tools for evaluating passive safety. These include:

* checkKovBreach: Determines whether the relative position is within the keep-out-volume (KOV)
* clroeProp: operational passive safety assessment (OPSA) using CLROE propagation
* stmProp: OPSA using state transition matrix (STM) propagation from a linearized model
* korim: OPSA using keep-out-region intersection method (KORIM)




# Four Tank System
## Running the Code

The code used contains the main simulation script and its required functions and model-data files. To run the simulations, open *MPCFourTankSystem.prj* in MATLAB, this add all the necessary files to the Matlab path.
Using the files in the FourTankSystem/scripts folder, the following results can be obtained:

* `mainStepResponses.m`: Chapter 4
* `mainLinearization.m`: Chapter 5
* `mainStateEstimationPiecewise.m` & `mainStateEstimationLangevin.m`: Chapter 6
* `mainControllerComp.m`: All Closed Loop Simulations (Chapters 3, 8, 9, 10, 11, 12)
  * Any combination of controllers (PIDs, LMPCs, NMPCs) state estimators (static/dynamic KF, augmented/non-augmented CDEKF ...), plant (linear/nonlinear) and disturbance model configuration
* `mainLinearEMPC.m` and `mainNoninearEMPC.m`: Chapter 13
* `mainSoftBoundActive.m` deeper dive on Chapter 10

## Movies
### PIDs
* Tracking Scenario: <https://youtu.be/UlE4n4ZjHd4>
* Disturbance Rejection Scenario: <https://youtu.be/bu7lG9mwAhQ>

### LMPCs
* Tracking Scenario: <https://youtu.be/Pe2rb6wHfk0>
* Disturbance Rejection Scenario: <https://youtu.be/2Cssu5VgfoQ>
### LMPC vs. NMPC
* Tracking Scenario: <https://youtu.be/cyMhyxG2q94>
* Disturbance Rejection Scenario: <https://youtu.be/3qbzYr4Sf3A>

### PIDs vs. MPCs}
* Tracking Scenario: <https://youtu.be/ZRSNEQp-e94> 
* Disturbance Rejection Scenario: <https://youtu.be/_Spz7L2DYZA>


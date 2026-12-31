# Four Tank System
## Running the Code

To run the simulations, open *MPCFourTankSystem.prj* in MATLAB. This adds all the necessary files to the MATLAB path. Stay in the main folder and run the scripts from the FourTankSystem/scripts folder.

Requirements: CasADi (added to the MATLAB path), Optimization Toolbox, Control System Toolbox and System Identification Toolbox (only for `mainNonlinearPEM.m`).

* `ModifiedSystem_openloop.m`: Chapter 2
* `mainStepResponses.m`: Chapter 4
* `mainLinearization.m`: Chapter 5
* `mainStateEstimationPiecewise.m` & `mainStateEstimationLangevin.m`: Chapter 6
* `mainControllerComp.m`: All Closed Loop Simulations (Chapters 3, 8, 9, 10, 11, 12). Controllers are selected by uncommenting them in the controllers list.
* `mainSoftBoundActive.m`: Chapter 10, reaching the soft bound
* `mainNonlinearPEM.m`: Chapter 12, parameter identification
* `mainLinearEMPC.m` and `mainNonlinearEMPC.m`: Chapter 13

## Movies
### PIDs
* Tracking Scenario: <https://youtu.be/UlE4n4ZjHd4>
* Disturbance Rejection Scenario: <https://youtu.be/bu7lG9mwAhQ>

### LMPCs
* Tracking Scenario: <https://youtu.be/Pe2rb6wHfk0>
* Disturbance Rejection Scenario: <https://youtu.be/2Cssu5VgfoQ>

### LMPC vs. NMPC
* Tracking Scenario: <https://youtu.be/3qbzYr4Sf3A>
* Disturbance Rejection Scenario: <https://youtu.be/cyMhyxG2q94>

### PIDs vs. MPCs
* Tracking Scenario: <https://youtu.be/ZRSNEQp-e94>
* Disturbance Rejection Scenario: <https://youtu.be/_Spz7L2DYZA>

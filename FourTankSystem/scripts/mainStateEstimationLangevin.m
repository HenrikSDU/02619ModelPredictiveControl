clear;
clc;
close all;
set(0, 'DefaultFigureWindowState', 'maximized');

%% 1. Load the 6-state discrete-time Langevin model

data = load('linearModel3.mat');

A  = data.A3disc;
B  = data.B3disc;
C  = data.C3disc;
G  = eye(6);          
Q  = data.Q3;
Ts = data.Ts;
p  = data.p;

sigmaMeasurement = 0.1; % [cm]
R = sigmaMeasurement^2 * eye(2);

nx = 6;
nu = 2;
ny = 2;

%% 2. Design the stationary 6-state Kalman filter

[KfxStatic, Pstationary, ReStationary] = DesignStationaryKalmanFilter(A, G, C, Q, R);

%% 3. Simulation settings & Input trajectory

t = (0:Ts:20*60)';
N = numel(t);

rng(1);

% Physical pump flow trajectory [cm^3/s]
uPhys = get_pump_input(t,N);             % Physical inputs (nonlinear plant)
dU    = uPhys - data.us;      % Deviation inputs (linear plant)

% Initial state covariance P0 (4 tank masses + 2 disturbance flows)
rho        = p(12);
Atank      = p(5:8);
sigmaH0    = 1;                      % [cm]
sigmaMass0 = rho * Atank * sigmaH0;  % [g]
sigmaFlow0 = [2; 2];                 % [cm^3/s]

P0 = diag([sigmaMass0.^2; sigmaFlow0.^2]);

% Initial state deviation (consistent with P0)
dx0_6state = chol(P0, 'lower') * randn(nx, 1);
x0Phys     = data.xss3(1:4) + dx0_6state(1:4); % Physical initial masses (4x1)

%% 4. Pack structs for simulation functions

linModel.A   = A;
linModel.B   = B;
linModel.G   = G;
linModel.C   = C;
linModel.xss = data.xss3; % 6x1: [xss; d_nominal]
linModel.us  = data.us;
linModel.yss = data.yss;

kfParams.Q         = Q;
kfParams.R         = R;
kfParams.P0        = P0;
kfParams.KfxStatic = KfxStatic;

% CD-EKF parameters (Eq. 2.26: zero state diffusion, Brownian disturbances)
sigma_F3 = sqrt(Q(5,5) / Ts);
sigma_F4 = sqrt(Q(6,6) / Ts);

cdekfParams.R       = R;
cdekfParams.P0      = P0;
cdekfParams.x0_est  = data.xss3; % [xss; d_nominal]
cdekfParams.sigma_a = [ zeros(4, 2);
                        sigma_F3, 0;
                        0,        sigma_F4 ];

%% 5. Run Linear 6-State Langevin Simulation

kfParamsLin        = kfParams;
kfParamsLin.x0_est = zeros(nx, 1); % Initial filter guess at dx = 0

simLin = SimulateLinearWithKF(t, dx0_6state, dU, p, linModel, kfParamsLin);

% Extract disturbance trajectories (states 5 and 6)
simLin.Dtrue    = data.xss3(5:6) + simLin.X(5:6,:);
simLin.Dstatic  = data.xss3(5:6) + simLin.XfilteredStatic(5:6,:);
simLin.Ddynamic = data.xss3(5:6) + simLin.XfilteredDynamic(5:6,:);

%% 6. Run Nonlinear Simulations (Independent vs. State-Dependent Langevin)

kfParamsNonlin        = kfParams;
kfParamsNonlin.x0_est = data.xss3; % Physical coordinates

disturbanceCases = {'langevin', 'langevinstatedependent'};
caseTitles       = {'Independent Langevin', 'State-Dependent Langevin'};
simNonlin        = cell(1, 2);

for c = 1:2
    % Generate reproducible disturbance trajectory d [2 x N]
    [dPhys, ~, ~] = GenerateDisturbances(t, Ts, disturbanceCases{c}, 1);

    s = rng; % Save RNG state for identical measurement noise
    out = SimulateNonlinearWithLinearKF(t, x0Phys, uPhys, dPhys, p, linModel, kfParamsNonlin);

    rng(s);  % Restore RNG state
    outCDEKF = SimulateNonlinearWithCDEKF(t, x0Phys, uPhys, dPhys, p, cdekfParams);

    % Convert mass estimates (states 1:4) to tank levels [cm]
    out.HallStatic  = out.XfilteredStatic(1:4,:)  ./ (rho * Atank);
    out.HallDynamic = out.XfilteredDynamic(1:4,:) ./ (rho * Atank);

    % Store true and estimated disturbances (states 5:6)
    out.Dtrue    = dPhys;
    out.Dstatic  = out.XfilteredStatic(5:6,:);
    out.Ddynamic = out.XfilteredDynamic(5:6,:);
    
    % Attach CD-EKF results
    out.HallCDEKF   = outCDEKF.HallCDEKF;
    out.Dcdekf      = outCDEKF.Dcdekf;

    simNonlin{c} = out;
end

%% 7. Plot Linear 6-State Simulation Results

plotLangevinResults(t, simLin.HallTrue, simLin.HallStatic, simLin.HallDynamic, ...
                    simLin.Dtrue, simLin.Dstatic, simLin.Ddynamic, ...
                    'Linear Langevin Model');

%% 8. Plot Nonlinear Simulation Results (Both Cases)
for c = 1:2
    out = simNonlin{c};
    plotLangevinResults(t, out.h, out.HallStatic, out.HallDynamic, ...
                        out.Dtrue, out.Dstatic, out.Ddynamic, ...
                        sprintf('Nonlinear Plant (%s)', caseTitles{c}), ...
                        out.HallCDEKF, out.Dcdekf);
end
%% 9. Print RMSE Comparison Tables

printLangevinMetrics(simLin.HallTrue, simLin.HallStatic, simLin.HallDynamic, ...
                     simLin.Dtrue, simLin.Dstatic, simLin.Ddynamic, ...
                     'Linear 6-State Langevin');

for c = 1:2
    out = simNonlin{c};
    printLangevinMetrics(out.h, out.HallStatic, out.HallDynamic, ...
                         out.Dtrue, out.Dstatic, out.Ddynamic, ...
                         sprintf('Nonlinear (%s)', caseTitles{c}), ...
                         out.HallCDEKF, out.Dcdekf);
end

%% 10. Save Langevin Figures to FourTankSystem/figs/Problem6

outDir = fullfile('FourTankSystem', 'figs', 'Problem6');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

figs = findall(0, 'Type', 'figure');
[~, idx] = sort([figs.Number]);
figs = figs(idx);

figNames = { ...
    '04_langevin_linear_levels', ...
    '05_langevin_linear_disturbances', ...
    '06_langevin_indep_nonlinear_levels', ...
    '07_langevin_indep_nonlinear_disturbances', ...
    '08_langevin_statedep_nonlinear_levels', ...
    '09_langevin_statedep_nonlinear_disturbances' ...
};

for k = 1:length(figs)
    if k <= length(figNames)
        fname = figNames{k};
    else
        fname = sprintf('langevin_figure_%02d', k);
    end
    exportgraphics(figs(k), fullfile(outDir, [fname '.png']), 'Resolution', 300);
end
fprintf('Saved %d Langevin figures to %s\n', length(figs), outDir);





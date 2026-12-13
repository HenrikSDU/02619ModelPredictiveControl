clear;
clc;
close all;
set(0, 'DefaultFigureWindowState', 'maximized');

%% 1. Load the discrete-time linear model

data = load('linearModel.mat');

A  = data.Adisc;
B  = data.Bdisc;
G  = data.Edisc;
C  = data.Cdisc;
Ts = data.Ts;
p  = data.p;

nx = size(A,1);
nu = size(B,2);
ny = size(C,1);
nw = size(G,2);

%% 2. Noise covariances & Stationary KF design

sigmaProcess     = 1;    % Flow standard deviation [cm^3/s]
sigmaMeasurement = 0.1;  % Level standard deviation [cm]

Q = sigmaProcess^2* Ts * eye(nw);
R = sigmaMeasurement^2 * eye(ny);

[KfxStatic, Pstationary, ReStationary] = DesignStationaryKalmanFilter(A, G, C, Q, R);

%% 3. Simulation settings & Input trajectory

t = (0:Ts:20*60)';
N = numel(t);

rng(1);

% Physical pump flow trajectory [cm^3/s]
uPhys = get_pump_input(t,N);             % Physical inputs (for nonlinear plant)
% Toggle to inject unknown step changes into the disturbances F3 and F4
addDisturbanceStep = true;


% Nominal disturbance trajectory for nonlinear plant
LQ = chol(Q, 'lower');
Dstep = zeros(nw, N);

if addDisturbanceStep
    Dstep(1, t >= 5*60)  = 10;  % +10 cm^3/s step in F3 at 5 min
    Dstep(2, t >= 12*60) = -5;  % -5 cm^3/s step in F4 at 12 min
end

dPhys = data.d + Dstep + LQ * randn(nw, N);


dU    = uPhys - data.us;      % Deviation inputs (for linear plant)

%dPhys = data.d + LQ * randn(nw, N);

% Initial uncertainty: standard deviation of 1 cm in each tank
rho        = p(12);
Atank      = p(5:8);
sigmaH0    = 1;                      % [cm]
sigmaMass0 = rho * Atank * sigmaH0;  % [g]

P0 = diag(sigmaMass0.^2);

% Simulated initial state deviation, consistent with P0
dx0    = chol(P0, 'lower') * randn(nx, 1);
x0Phys = data.xss + dx0;

%% 4. Pack structs for simulation functions

linModel.A   = A;
linModel.B   = B;
linModel.G   = G;
linModel.C   = C;
linModel.xss = data.xss;
linModel.us  = data.us;
linModel.yss = data.yss;

% Plain linear KF parameters (used directly in Section 5)
kfParams.Q         = Q;
kfParams.R         = R;
kfParams.P0        = P0;
kfParams.KfxStatic = KfxStatic;
kfParams.x0_est    = zeros(nx, 1); % Deviation coordinates for SimulateLinearWithKF

% Physical-coordinate copy for plain linear KFs on the nonlinear plant
kfParamsNonlin        = kfParams;
kfParamsNonlin.x0_est = data.xss;

% Augmented Linear KF setup (6 states: 4 tank masses + 2 random-walk disturbances)
sigmaFlow0 = [2; 2];
sigma_F3   = 1.0;
sigma_F4   = 1.0;

augLinModel.A   = [A, G; zeros(2, 4), eye(2)];
augLinModel.B   = [B; zeros(2, 2)];
augLinModel.G   = [zeros(4, 2); eye(2)];
augLinModel.C   = [C, zeros(2, 2)];
augLinModel.xss = [data.xss; data.d];
augLinModel.us  = data.us;
augLinModel.yss = data.yss;

Q_aug  = diag([sigma_F3^2, sigma_F4^2]) * Ts;
P0_aug = blkdiag(P0, diag(sigmaFlow0.^2));

augKfParams.Q         = Q_aug;
augKfParams.R         = R;
augKfParams.P0        = P0_aug;
augKfParams.KfxStatic = DesignStationaryKalmanFilter(augLinModel.A, augLinModel.G, augLinModel.C, Q_aug, R);
augKfParams.x0_est    = [data.xss; data.d];

% CD-EKF setup
cdekfParams.R       = R;
cdekfParams.P0      = P0_aug;
cdekfParams.x0_est  = [data.xss; data.d];
cdekfParams.sigma_a = [ zeros(4, 2);
                        sigma_F3, 0;
                        0,        sigma_F4 ];

%% 5. Run Linear Simulation (Plain Stationary & Dynamic KFs)
simLin = SimulateLinearWithKF(t, dx0, dU, p, linModel, kfParams);

%% 6. Run Nonlinear Simulation (Plain KFs + Augmented KF + CD-EKF)
s = rng;
simNonlin = SimulateNonlinearWithLinearKF(t, x0Phys, uPhys, dPhys, p, linModel, kfParamsNonlin);

rng(s);
simNonlinAug = SimulateNonlinearWithLinearKF(t, x0Phys, uPhys, dPhys, p, augLinModel, augKfParams);

rng(s);
simNonlinCDEKF = SimulateNonlinearWithCDEKF(t, x0Phys, uPhys, dPhys, p, cdekfParams);

% Convert nonlinear physical state estimates to tank levels [cm]
simNonlin.HallStatic     = simNonlin.XfilteredStatic      ./ (rho * Atank);
simNonlin.HallDynamic    = simNonlin.XfilteredDynamic     ./ (rho * Atank);
simNonlin.HallAugDynamic = simNonlinAug.XfilteredDynamic(1:4,:) ./ (rho * Atank);
simNonlin.DaugDynamic    = simNonlinAug.XfilteredDynamic(5:6,:);
simNonlin.HallCDEKF      = simNonlinCDEKF.HallCDEKF;
simNonlin.Dcdekf         = simNonlinCDEKF.Dcdekf;

%% 7. Plot Linear Simulation Results (Piecewise-Constant Model)

figure('Color','w');
for i = 1:nx
    subplot(2,2,i);
    plot(t/60, simLin.HallTrue(i,:),    'k',  'LineWidth', 1.4); hold on;
    plot(t/60, simLin.HallStatic(i,:),  '--', 'LineWidth', 1.2);
    plot(t/60, simLin.HallDynamic(i,:), ':',  'LineWidth', 1.4);

    xlabel('Time [min]');
    ylabel(sprintf('h_%d [cm]', i));
    legend('True', 'Stationary KF', 'Dynamic KF', 'Location', 'best');
    grid on;
end
sgtitle('Linear Plant (Piecewise-Constant Disturbance): Stationary vs. Dynamic KF');

%% 8. Plot Nonlinear Simulation Results (Piecewise-Constant Model)

figure('Color','w');
for i = 1:nx
    subplot(2,2,i);
    plot(t/60, simNonlin.h(i,:),              'k',  'LineWidth', 1.4); hold on;
    plot(t/60, simNonlin.HallStatic(i,:),     '--', 'LineWidth', 1.2);
    plot(t/60, simNonlin.HallDynamic(i,:),    ':',  'LineWidth', 1.4);
    plot(t/60, simNonlin.HallAugDynamic(i,:), 'b-', 'LineWidth', 1.2);
    plot(t/60, simNonlin.HallCDEKF(i,:),      'r-.','LineWidth', 1.3);

    xlabel('Time [min]');
    ylabel(sprintf('h_%d [cm]', i));
    legend('True (Nonlinear)', 'Stationary KF', 'Dynamic KF', 'Augmented KF', 'CD-EKF', 'Location', 'best');
    grid on;
end
sgtitle('Nonlinear Plant (Piecewise-Constant Disturbance): Linear KFs vs. Augmented KF & CD-EKF'); % 
%if addDisturbanceStep
    figure('Color','w');
    for i = 1:nw
        subplot(nw, 1, i);
        stairs(t/60, dPhys(i,:),             'Color', [0.75 0.75 0.75], 'LineWidth', 0.8); hold on;
        stairs(t/60, data.d(i) + Dstep(i,:), 'k',  'LineWidth', 1.5);
        plot(t/60,   simNonlin.DaugDynamic(i,:), 'b-',  'LineWidth', 1.3);
        plot(t/60,   simNonlin.Dcdekf(i,:),      'r-.', 'LineWidth', 1.4);

        xlabel('Time [min]');
        ylabel(sprintf('F_%d [cm^3/s]', i+2));
        legend('Actual disturbance', 'True mean disturbance', 'Augmented KF', 'CD-EKF', 'Location', 'best');
        grid on;
    end
    sgtitle('Piecewise-Constant Disturbance: Disturbance Estimation');
%end

%% 9. Compare Estimation Errors (RMSE)

Tank = (1:nx)';

% Linear plant RMSE
RMSE_lin_static  = sqrt(mean((simLin.HallStatic  - simLin.HallTrue).^2, 2));
RMSE_lin_dynamic = sqrt(mean((simLin.HallDynamic - simLin.HallTrue).^2, 2));

ErrorComparisonLinear = table(Tank, RMSE_lin_static, RMSE_lin_dynamic)

% Nonlinear plant RMSE
RMSE_nonlin_static  = sqrt(mean((simNonlin.HallStatic     - simNonlin.h).^2, 2));
RMSE_nonlin_dynamic = sqrt(mean((simNonlin.HallDynamic    - simNonlin.h).^2, 2));
RMSE_nonlin_aug     = sqrt(mean((simNonlin.HallAugDynamic - simNonlin.h).^2, 2));
RMSE_nonlin_cdekf   = sqrt(mean((simNonlin.HallCDEKF      - simNonlin.h).^2, 2));

ErrorComparisonNonlinear = table(Tank, RMSE_nonlin_static, RMSE_nonlin_dynamic, RMSE_nonlin_aug, RMSE_nonlin_cdekf)


%% 10. Save Piecewise-Constant Figures to FourTankSystem/figs/Problem6

outDir = fullfile('FourTankSystem', 'figs', 'Problem6');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

figs = findall(0, 'Type', 'figure');
[~, idx] = sort([figs.Number]);
figs = figs(idx);

figNames = { ...
    '01_piecewise_linear_kf', ...
    '02_piecewise_nonlinear_kf_vs_cdekf', ...
    '03_piecewise_cdekf_disturbance_est' ...
};

for k = 1:length(figs)
    if k <= length(figNames)
        fname = figNames{k};
    else
        fname = sprintf('piecewise_figure_%02d', k);
    end
    exportgraphics(figs(k), fullfile(outDir, [fname '.png']), 'Resolution', 300);
end
fprintf('Saved %d piecewise-constant figures to %s\n', length(figs), outDir);
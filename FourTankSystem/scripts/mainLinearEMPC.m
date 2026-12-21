clear;
clc;
close all;

%% Load linearized model data for LP design and operating point

modelDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'data');
data     = load(fullfile(modelDir, 'linearModel.mat'));

A  = data.Adisc;
B  = data.Bdisc;
C  = data.Cdisc;
E  = data.Edisc;
Ts = data.Ts;
p  = data.p;

nu = numel(data.us);
ny = numel(data.yss);

%% Soft Economic MPC design

Npred = 1*60;
uMin  = data.us - [20; 20];
uMax  = data.us + [20; 20];
duMin = -[1; 1];
duMax = [1; 1];

yRefMin = data.yss + [1.5; 1.0];
r       = yRefMin - data.yss;
rho     = [10^5; 10^5];

mpc = DesignSoftEconomicMPC( ...
    A, B, C, Npred, rho, data.us, uMin, uMax, data.yss, E, duMin, duMax);

%% Augmented CD-EKF parameters (4 tank masses + 2 disturbances)

sigmaMeasurement = 0.1;  % [cm]
R = sigmaMeasurement^2 * eye(ny);

rhoFluid   = p(12);
Atank      = p(5:8);
sigmaMass0 = rhoFluid * Atank * 1;  % 1 cm initial level std [g]
sigmaFlow0 = [2; 2];                % [cm^3/s]
sigma_F3   = 1.0;
sigma_F4   = 1.0;

cdekfParams.R       = R;
cdekfParams.P0      = blkdiag(diag(sigmaMass0.^2), diag(sigmaFlow0.^2));
cdekfParams.x0_est  = [data.xss; data.d];
cdekfParams.sigma_a = [zeros(4, 2);
                       sigma_F3, 0;
                       0,        sigma_F4];

%% Simulation settings and pumping cost profile

minutes = 8;
t       = (0:Ts:minutes*60)';
Nt      = numel(t);
tExt    = (0:Ts:(minutes*60 + Npred*Ts))';

cost_u = [0.25 + 0.15 * sin(12 * 2 * pi * tExt / (5 * 60)), ...
            0.35 - 0.25 * sin(12 * 2 * pi * tExt / (5 * 60))]';

cfg = struct();
cfg.xss              = data.xss;
cfg.us               = data.us;
cfg.ds               = data.d;
cfg.yss              = data.yss;
cfg.zss              = data.yss;
cfg.Adisc            = A;
cfg.Bdisc            = B;
cfg.Cdisc            = C;
cfg.Cz               = C;
cfg.Edisc            = E;
cfg.R                = R;
cfg.seed             = 1;
cfg.kf               = cdekfParams;
cfg.r                = r;
cfg.cProfile         = cost_u;
cfg.useEstimatedDist = true;

%% Closed-loop simulation

simOut = SimulateClosedLoop( ...
    t, data.xss, p, 'nonlinear', 'cdekf', 'fixed', ...
    mpc, 'softEconomic', cfg);

%% Constraint checks and summary

Uabsolute        = simOut.u;
V                = simOut.slack;
Udev             = Uabsolute - data.us;
moves            = [Udev(:, 1), diff(Udev, 1, 2)];
real_cost        = cost_u(:, 1:Nt-1);
totalPumpingCost = sum(sum(real_cost .* Uabsolute, 1)) * Ts;

tol = 1e-6;
lower     = repmat(uMin, 1, Nt-1);
upper     = repmat(uMax, 1, Nt-1);
moveLower = repmat(duMin, 1, Nt-1);
moveUpper = repmat(duMax, 1, Nt-1);

assert(all(Uabsolute(:) >= lower(:) - tol) && ...
       all(Uabsolute(:) <= upper(:) + tol), ...
       'Applied pump flow exceeds an input bound.');
assert(all(moves(:) >= moveLower(:) - tol) && ...
       all(moves(:) <= moveUpper(:) + tol), ...
       'Applied pump change exceeds a move bound.');

fprintf('First pump flow:    [%.2f, %.2f] cm^3/s\n', Uabsolute(:, 1));
fprintf('Final levels:       [%.2f, %.2f] cm\n', simOut.z(:, end));
fprintf('Peak slack:         [%.3f, %.3f] cm\n', max(V, [], 2));
fprintf('Total pumping cost: %.2f\n', totalPumpingCost);

PlotSoftEconomic(simOut, uMin, uMax, data.us, real_cost);

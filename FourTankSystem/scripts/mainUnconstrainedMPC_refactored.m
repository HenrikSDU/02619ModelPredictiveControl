clear;
clc;
close all;
set(0, 'DefaultFigureWindowState', 'maximized');

%% Load linearized discrete-time model (Problem 5) and identified model (Problem 4)

modelDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'data');
data = load(fullfile(modelDir, 'linearModel.mat'));
identified = load(fullfile(modelDir, 'identifiedModel.mat'));

assert(norm(identified.us - data.us) < 1e-9, ...
       'The identified and physical models use different pump operating points.');

A  = data.Adisc;
B  = data.Bdisc;
Cz = data.Cdisc;
C  = data.Cdisc;
G  = data.Edisc;
Ts = data.Ts;

nx = size(A, 1);
nu = size(B, 2);
nz = size(Cz, 1);

sysIdentifiedDisc = ss(c2d(identified.Gidentified, Ts, 'zoh'));
[Aid, Bid, Cid, Did] = ssdata(sysIdentifiedDisc);
assert(norm(Did, 'fro') < 1e-10, ...
       'The MPC prediction assumes no direct input-to-output term.');

%% Design MPC controllers

Npred = 60;  % Prediction horizon: Npred*Ts = 60 s for the saved model
Wz    = eye(nz);
Wu    = 0*sqrt(1e-3) * eye(nu);
Wdu   = sqrt(1e-3) * eye(nu);

mpc           = DesignUnconstrainedMPC(A, B, Cz, Npred, Wz, Wu, Wdu);
mpcIdentified = DesignUnconstrainedMPC(Aid, Bid, Cid, Npred, Wz, Wu, Wdu);

%% Shared simulation settings and filter tuning


sigmaProcess     = 1;    % Assumed flow uncertainty [cm^3/s]
sigmaMeasurement = 0.1;  % Sensor noise standard deviation [cm]
Q = sigmaProcess^2 * eye(2);
R = sigmaMeasurement^2 * eye(2);


[KfxStatic, ~, ~] = DesignStationaryKalmanFilter(A, G, C, Q, R);

rho   = data.p(12);
Atank = data.p(5:8);
P0    = diag((rho * Atank * 1).^2);

sigmaFlow0 = [1; 1];   % Initial disturbance uncertainty [cm^3/s]
sigma_F3   = 1;     
sigma_F4   = 1.0;     

P0_aug  = blkdiag(P0, diag(sigmaFlow0.^2));
x0_aug  = [data.xss; data.d];
sigma_a = [zeros(4, 2);
           sigma_F3, 0;
           0,        sigma_F4];


%% Scenario definitions

scenarios = {
    struct('title', 'Unconstrained MPC: linear plant and known states', ...
           'plantType', 'linear', 'kfType', 'true', 'mpc', mpc, ...
           'A', A, 'B', B, 'C', C, 'Cz', Cz, ...
           'xss', data.xss, 'levelLabel', 'Actual level', ...
           'plotAllLevels', false)
    struct('title', 'Unconstrained MPC: nonlinear plant and known states', ...
           'plantType', 'nonlinear', 'kfType', 'true', 'mpc', mpc, ...
           'A', A, 'B', B, 'C', C, 'Cz', Cz, ...
           'xss', data.xss, 'levelLabel', 'Actual level', ...
           'plotAllLevels', false)
    struct('title', 'Unconstrained MPC: nonlinear plant and stationary KF', ...
           'plantType', 'nonlinear', 'kfType', 'kfStatic', 'mpc', mpc, ...
           'A', A, 'B', B, 'C', C, 'Cz', Cz, ...
           'xss', data.xss, 'levelLabel', 'True level', ...
           'plotAllLevels', true)
    struct('title', 'Unconstrained MPC: nonlinear plant and dynamic KF', ...
           'plantType', 'nonlinear', 'kfType', 'kfDynamic', 'mpc', mpc, ...
           'A', A, 'B', B, 'C', C, 'Cz', Cz, ...
           'xss', data.xss, 'levelLabel', 'True level', ...
           'plotAllLevels', true)
    struct('title', 'Unconstrained MPC: identified model from Problem 4', ...
           'plantType', 'linear', 'kfType', 'true', 'mpc', mpcIdentified, ...
           'A', Aid, 'B', Bid, 'C', Cid, 'Cz', Cid, ...
           'xss', zeros(size(Aid, 1), 1), 'levelLabel', 'Identified-model level', ...
           'plotAllLevels', false)
   struct('title', 'Unconstrained MPC: nonlinear plant and CD-EKF', ...
           'plantType', 'nonlinear', 'kfType', 'cdekf', 'mpc', mpc, ...
           'A', A, 'B', B, 'C', C, 'Cz', Cz, ...
           'xss', data.xss, 'levelLabel', 'True level', ...
           'plotAllLevels', true)

};

%% Run all scenarios via SimulateClosedLoop and plot

t  = (0:Ts:45*60)';
Nt = numel(t);

% Physical piecewise-constant reference [cm]
zRef = zeros(2, Nt);

% Tank 1: 20 cm (0-10 min), 30 cm (10-30 min), 20 cm (30-45 min)
zRef(1, t <  10*60)             = 20;
zRef(1, t >= 10*60 & t < 30*60) = 30;
zRef(1, t >= 30*60)             = 20;

% Tank 2: 30 cm (0-15 min), 35 cm (15-25 min), 25 cm (25-40 min), 30 cm (40-45 min)
zRef(2, t <  15*60)             = 30;
zRef(2, t >= 15*60 & t < 25*60) = 35;
zRef(2, t >= 25*60 & t < 40*60) = 25;
zRef(2, t >= 40*60)             = 30;

nScenarios = numel(scenarios);
simResults = cell(1, nScenarios);
labels     = cell(1, nScenarios);

for s = 1:nScenarios
    sc = scenarios{s};

    cfg = struct();
    cfg.xss   = sc.xss;
    cfg.us    = data.us;
    cfg.ds    = data.d;
    cfg.yss   = data.yss;
    cfg.zss   = data.yss;
    cfg.Adisc = sc.A;
    cfg.Bdisc = sc.B;
    cfg.Cdisc = sc.C;
    cfg.Cz    = sc.Cz;
    cfg.Gdisc = G;
    cfg.R     = R;
    cfg.seed  = 1;
    cfg.r     = zRef - data.yss;
    cfg.ubar  = zeros(nu, 1);

    if strcmpi(sc.kfType, 'cdekf')
        cfg.kf = struct('P0', P0_aug, ...
                        'x0_est', x0_aug, ...
                        'sigma_a', sigma_a);
    else
        cfg.kf = struct('KfxStatic', KfxStatic, ...
                        'Q', Q, ...
                        'P0', P0, ...
                        'x0_est', zeros(size(sc.A, 1), 1));
    end

    simOut = SimulateClosedLoop( ...
        t, sc.xss, data.p, sc.plantType, sc.kfType, 'fixed', ...
        sc.mpc, 'unconstrained', cfg);

    simResults{s} = simOut;
    labels{s}     = sc.title;

    PlotResponse(simOut, data.us, sc);

    if sc.plotAllLevels
        PlotAllLevels(simOut);
    end
end

PlotTrackingHistograms(simResults, labels);

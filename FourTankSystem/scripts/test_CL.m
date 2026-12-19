clear;
clc;
close all;

%% Parameters and steady-state operating point

p = FourTankStandardParams();
[us, d] = FourTankOperatingInputs();

xs0 = [12000; 9000; 5000; 2500];
xss = fsolve(@ModifiedFourTankSystemWrap, xs0, [], us, p, d);

hss = FourTankSystemLevels(xss, p);
yss = FourTankSystemSensor(xss, p);
zss = FourTankSystemOutput(xss, p);

fprintf('Steady-state levels:\n');
disp(yss);

fprintf('Steady-state masses:\n');
disp(xss);

%% Linear model data and noise covariances

data = load('linearModel.mat');

A  = data.Adisc;
B  = data.Bdisc;
G  = data.Edisc;
C  = data.Cdisc;
Ts = data.Ts;
p  = data.p;

nx = size(A, 1);
nu = size(B, 2);
ny = size(C, 1);
nw = size(G, 2);

sigmaProcess     = 1;    % Flow standard deviation [cm^3/s]
sigmaMeasurement = 0.1;  % Level standard deviation [cm]

Q = sigmaProcess^2 * Ts * eye(nw);
R = sigmaMeasurement^2 * eye(ny);

rho        = p(12);
Atank      = p(5:8);
sigmaH0    = 1;                      % [cm]
sigmaMass0 = rho * Atank * sigmaH0;  % [g]
sigmaFlow0 = [2; 2];
P0 = diag(sigmaMass0.^2);

sigma_F3 = 1.0;
sigma_F4 = 1.0;

P0_aug = blkdiag(P0, diag(sigmaFlow0.^2));

cdekfParams.R       = R;
cdekfParams.P0      = P0_aug;
cdekfParams.x0_est  = [data.xss; data.d];
cdekfParams.sigma_a = [zeros(4, 2);
                       sigma_F3, 0;
                       0,        sigma_F4];

%% NMPC design

Npred     = 20;
nSubsteps = 5;
Wz        = eye(2);
Wdu       = sqrt(1e-3) * eye(2);
umin      = [0; 0];
umax      = [1000; 1000];

model = BuildFourTankCasadi(p);
F     = BuildFourTankDiscreteCasadi(model, Ts, nSubsteps);
mpc   = DesignNMPCMultipleShooting(model, F, Npred, Wz, Wdu, umin, umax);
mpc.N = mpc.Npred;

%% Closed-loop configuration and simulation

t          = (0:Ts:10*60)';
zReference = zss + [2; 1];
Rreference = repmat(zReference, 1, Npred);

cfg.xss   = xss;
cfg.us    = us;
cfg.ds    = d;
cfg.yss   = FourTankSystemSensor(xss, p);
cfg.zss   = zss;
cfg.Adisc = A;
cfg.Bdisc = B;
cfg.Cdisc = C;
cfg.Gdisc = G;
cfg.R     = cdekfParams.R;
cfg.kf    = cdekfParams;
cfg.r     = Rreference;

simOut = SimulateClosedLoop( ...
    t, xss, p, 'nonlinear', 'cdekf', 'piecewise', mpc, 'nmpc', cfg);

plot_simOut(simOut,cfg)
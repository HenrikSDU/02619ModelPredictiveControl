clear;
clc;
close all;

% Problem 10: soft output bound that is actually reached.
% Same scenario as the reference tracking in mainControllerComp.m, but with
% an upper bound on h1 of 38 cm, while the reference goes up to about 40 cm.
% The run is repeated for different slack penalties.

%% Settings to choose

useAugKF = true;             % true:  6-state LMPC with augmented linear KF
                             % false: 4-state LMPC with CD-EKF
h1Max    = 38;               % Upper soft bound on h1 [cm]
rhoList  = [1, 10, 1e4];     % Slack penalties to compare

%% Load linearized model data and operating point

rootDir = fileparts(fileparts(mfilename('fullpath')));
data    = load(fullfile(rootDir, 'data', 'linearModel.mat'));

A  = data.Adisc;
B  = data.Bdisc;
Cz = data.Cdisc;
E  = data.Edisc;
Ts = data.Ts;
p  = data.p;

nu = size(B, 2);
nz = size(Cz, 1);

%% Controller parameters (same as in mainControllerComp.m)

Npred = 20;
Wz    = eye(nz);
Wu    = zeros(nu);
Wdu   = sqrt(1e-3) * eye(nu);

uMin  = [0; 0];
uMax  = [500; 500];
duMin = -[40; 40];
duMax = [40; 40];

zMin = data.yss - [15; 15];
zMax = [h1Max; data.yss(2) + 15];

%% Estimator parameters (same as in mainControllerComp.m)

R          = 0.1^2 * eye(nz);
sigmaMass0 = p(12) * p(5:8);
sigmaFlow0 = [2; 2];

kf.R  = R;
kf.P0 = blkdiag(diag(sigmaMass0.^2), diag(sigmaFlow0.^2));

if useAugKF
    kfType    = 'augkf';
    kf.Q      = eye(2) * Ts;
    kf.x0_est = zeros(6, 1);

    Ampc = [A, E; zeros(2, 4), eye(2)];
    Bmpc = [B; zeros(2, 2)];
    Cmpc = [Cz, zeros(2, 2)];
else
    kfType     = 'cdekf';
    kf.sigma_a = [zeros(4, 2); eye(2)];
    kf.x0_est  = [data.xss; data.d];

    Ampc = A;
    Bmpc = B;
    Cmpc = Cz;
end

%% References: same 45-minute sequence as in mainControllerComp.m

t    = (0:Ts:45*60)';
tMin = t / 60;
zRef = repmat(data.yss, 1, numel(t));
zRef(1, tMin >= 10 & tMin < 30) = data.yss(1) + 10;
zRef(2, tMin >= 15 & tMin < 25) = data.yss(2) + 5;
zRef(2, tMin >= 25 & tMin < 40) = data.yss(2) - 5;

%% Simulation configuration

cfg = struct();
cfg.xss   = data.xss;
cfg.us    = data.us;
cfg.ds    = data.d;
cfg.yss   = data.yss;
cfg.zss   = data.yss;
cfg.Adisc = A;
cfg.Bdisc = B;
cfg.Cdisc = Cz;
cfg.Cz    = Cz;
cfg.Edisc = E;
cfg.R     = R;
cfg.seed  = 1;
cfg.kf    = kf;
cfg.ubar  = zeros(nu, 1);
cfg.r     = zRef - data.yss;
cfg.dStep = zeros(2, numel(t));
cfg.useEstimatedDist = useAugKF;

%% Run one simulation per slack penalty

nRuns   = numel(rhoList);
results = cell(1, nRuns);
labels  = cell(1, nRuns);
hold1   = tMin >= 12 & tMin < 29;    % h1 has settled at the bound here

fprintf('%10s %14s %12s %14s %10s\n', ...
        'rho', 'mean h1 [cm]', 'max h1 [cm]', 'max slack [cm]', 'NISdU');

for i = 1:nRuns
    mpc = DesignInputSoftConstrainedMPC( ...
        Ampc, Bmpc, Cmpc, Npred, Wz, Wu, Wdu, ...
        data.us, uMin, uMax, data.yss, zMin, zMax, rhoList(i), duMin, duMax);

    out = SimulateClosedLoop( ...
        t, data.xss, p, 'nonlinear', kfType, 'fixed', mpc, 'soft', cfg);

    results{i} = out;
    labels{i}  = sprintf('\\rho = %g', rhoList(i));

    fprintf('%10g %14.2f %12.2f %14.3f %10.2f\n', rhoList(i), ...
            mean(out.z(1, hold1)), max(out.z(1, :)), max(out.slack(1, :)), ...
            mean(sum(diff(out.u, 1, 2).^2, 1)));
end

%% Plot h1 with bound, pump flow F1 and slack

fig = figure('Color', 'w', 'Position', [100, 100, 900, 750]);

subplot(3, 1, 1);
hold on;
for i = 1:nRuns
    plot(tMin, results{i}.z(1, :), 'LineWidth', 1.3);
end
plot(tMin, zRef(1, :), 'k--', 'LineWidth', 1.2);
plot(tMin([1, end]), [h1Max, h1Max], 'r:', 'LineWidth', 1.6);
ylabel('h_1 [cm]');
legend([labels, {'Reference', 'Soft bound'}], 'Location', 'northeast');
xlim([5, 45]);
grid on;

subplot(3, 1, 2);
hold on;
for i = 1:nRuns
    stairs(tMin(1:end-1), results{i}.u(1, :), 'LineWidth', 1.1);
end
ylabel('F_1 [cm^3/s]');
xlim([5, 45]);
grid on;

subplot(3, 1, 3);
hold on;
for i = 1:nRuns
    stairs(tMin(1:end-1), results{i}.slack(1, :), 'LineWidth', 1.1);
end
xlabel('Time [min]');
ylabel('Slack for h_1 [cm]');
xlim([5, 45]);
grid on;

figFile = fullfile(rootDir, 'figs', 'siconMPCactivebound.png');
exportgraphics(fig, figFile, 'Resolution', 300);
fprintf('\nFigure saved in %s\n', figFile);

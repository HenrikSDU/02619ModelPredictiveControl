clear;
clc;
close all;

% Problem 13: nonlinear economic MPC compared with the linear economic MPC.
% Both controllers get the same nonlinear plant, cost, noise and constraints.
% The linear one uses the augmented linear Kalman filter, the nonlinear one
% the CD-EKF. Two scenarios are simulated:
%   1. Same as in mainLinearEMPC.m, close to the operating point
%   2. Minimum levels further away from the operating point

%% Load linearized model data and operating point

rootDir = fileparts(fileparts(mfilename('fullpath')));
data    = load(fullfile(rootDir, 'data', 'linearModel.mat'));

A  = data.Adisc;
B  = data.Bdisc;
C  = data.Cdisc;
E  = data.Edisc;
Ts = data.Ts;
p  = data.p;

ny = numel(data.yss);

%% Shared settings (same as in mainLinearEMPC.m)

Npred     = 60;
nSubsteps = 5;
rho       = [1e5; 1e5];

%% Scenarios

scenarios(1).name    = 'Close to the operating point';
scenarios(1).file    = 'NEMPCclose.png';
scenarios(1).rMin    = [1.5; 1.0];        % Minimum levels above yss [cm]
scenarios(1).uRange  = [20; 20];          % Input bounds around us [cm^3/s]
scenarios(1).du      = [1; 1];            % Rate limit [cm^3/s per sample]
scenarios(1).minutes = 8;

scenarios(2).name    = 'Further away from the operating point';
scenarios(2).file    = 'NEMPCfar.png';
scenarios(2).rMin    = [10; -5];
scenarios(2).uRange  = [200; 200];
scenarios(2).du      = [5; 5];
scenarios(2).minutes = 15;

%% Augmented CD-EKF parameters (same as in mainLinearEMPC.m)

R          = 0.1^2 * eye(ny);
sigmaMass0 = p(12) * p(5:8);
sigmaFlow0 = [2; 2];

kf.R       = R;
kf.P0      = blkdiag(diag(sigmaMass0.^2), diag(sigmaFlow0.^2));
kf.x0_est  = [data.xss; data.d];
kf.sigma_a = [zeros(4, 2); eye(2)];

%% Augmented linear Kalman filter parameters (for the linear economic MPC)

kfAug.P0     = kf.P0;
kfAug.x0_est = zeros(6, 1);               % Deviations from the operating point
kfAug.Q      = eye(2) * Ts;

kfTypes  = {'augkf', 'cdekf'};
kfParams = {kfAug, kf};

%% Nonlinear prediction model

model = BuildFourTankCasadi(p);
F     = BuildFourTankDiscreteCasadi(model, Ts, nSubsteps);

%% Simulate and compare

mpcTypes = {'softEconomic', 'nonlinearEconomic'};
labels   = {'Linear', 'Nonlinear'};

for s = 1:numel(scenarios)
    sc   = scenarios(s);
    uMin = data.us - sc.uRange;
    uMax = data.us + sc.uRange;

    mpcs = { ...
        DesignSoftEconomicMPC(A, B, C, Npred, rho, data.us, uMin, uMax, ...
                              data.yss, E, -sc.du, sc.du), ...
        DesignNonlinearEconomicMPC(model, F, Npred, rho, uMin, uMax, ...
                                   -sc.du, sc.du)};

    t    = (0:Ts:sc.minutes*60)';
    tExt = (0:Ts:(sc.minutes*60 + Npred*Ts))';
    cost = [0.25 + 0.15*sin(2*pi*tExt/25), ...
            0.35 - 0.25*sin(2*pi*tExt/25)]';

    cfg = struct();
    cfg.xss      = data.xss;
    cfg.us       = data.us;
    cfg.ds       = data.d;
    cfg.yss      = data.yss;
    cfg.zss      = data.yss;
    cfg.Adisc    = A;
    cfg.Bdisc    = B;
    cfg.Cdisc    = C;
    cfg.Cz       = C;
    cfg.Edisc    = E;
    cfg.R        = R;
    cfg.seed     = 1;
    cfg.kf       = kf;
    cfg.r        = sc.rMin;
    cfg.cProfile = cost;
    cfg.useEstimatedDist = true;

    results = cell(1, 2);
    yMin    = data.yss + sc.rMin;
    late    = t >= t(end)/2;              % Second half: startup is over

    fprintf('\n%s\n', sc.name);
    fprintf('%-10s %12s %12s %12s %12s %12s\n', 'EMPC', 'Total cost', ...
            'mean h1-min', 'mean h2-min', 'below [%]', 'ms/step');

    for i = 1:2
        cfg.kf = kfParams{i};
        timer = tic;
        out   = SimulateClosedLoop(t, data.xss, p, 'nonlinear', kfTypes{i}, ...
                                   'fixed', mpcs{i}, mpcTypes{i}, cfg);
        msPerStep = 1000 * toc(timer) / (numel(t) - 1);
        results{i} = out;

        % Check that the hard constraints hold
        moves = diff([data.us, out.u], 1, 2);
        tol   = 1e-4;
        assert(all(all(out.u >= uMin - tol & out.u <= uMax + tol)), ...
               'A pump flow exceeds its bounds.');
        assert(all(all(abs(moves) <= sc.du + tol)), ...
               'A pump flow exceeds its rate limit.');

        totalCost = sum(sum(cost(:, 1:numel(t)-1) .* out.u)) * Ts;
        margin    = out.z(:, late) - yMin;
        below     = 100 * mean(margin(:) < 0);

        fprintf('%-10s %12.1f %12.3f %12.3f %12.1f %12.1f\n', labels{i}, ...
                totalCost, mean(margin(1, :)), mean(margin(2, :)), ...
                below, msPerStep);
    end

    % Plot levels, pump flows and cost
    fig  = figure('Color', 'w', 'Position', [100, 100, 1000, 750]);
    tMin = t / 60;

    for i = 1:2
        subplot(3, 2, i);
        hold on;
        plot(tMin, results{1}.z(i, :), 'LineWidth', 1.3);
        plot(tMin, results{2}.z(i, :), '--', 'LineWidth', 1.3);
        plot(tMin([1, end]), yMin([i, i]), 'k:', 'LineWidth', 1.2);
        ylabel(sprintf('h_%d [cm]', i));
        if i == 1
            legend('Linear EMPC', 'Nonlinear EMPC', 'Minimum level', ...
                   'Location', 'southeast');
        end
        xlim([0, sc.minutes]);
        grid on;

        subplot(3, 2, 2 + i);
        hold on;
        stairs(tMin(1:end-1), results{1}.u(i, :), 'LineWidth', 1.2);
        stairs(tMin(1:end-1), results{2}.u(i, :), '--', 'LineWidth', 1.2);
        ylabel(sprintf('F_%d [cm^3/s]', i));
        xlim([0, sc.minutes]);
        grid on;

        subplot(3, 2, 4 + i);
        plot(tMin, cost(i, 1:numel(t)), 'm', 'LineWidth', 1.2);
        xlabel('Time [min]');
        ylabel(sprintf('Cost c_%d', i));
        xlim([0, sc.minutes]);
        grid on;
    end

    figFile = fullfile(rootDir, 'figs', sc.file);
    exportgraphics(fig, figFile, 'Resolution', 300);
end

clear;
clc;
close all;

%% Load linearized model data and operating point

modelDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'data');
data     = load(fullfile(modelDir, 'linearModel.mat'));

A  = data.Adisc;
B  = data.Bdisc;
Cz = data.Cdisc;
E  = data.Edisc;
Ts = data.Ts;
p  = data.p;

nx = size(A, 1);
nu = size(B, 2);
nz = size(Cz, 1);

%% Shared controller parameters

Npred     = 20;
nSubsteps = 5;

Wz         = eye(nz);
Wu         = zeros(nu);                 % No penalty pulling u back to nominal us
Wdu        =  sqrt(10^-3)* eye(nu);
softWeight = 1e4;


uMin  = [0; 0];
uMax  = [500; 500];
duMin = -[40; 40];
duMax = [40; 40];

zMin = data.yss - [15; 15];
zMax = data.yss + [15; 15];

% Non-augmented 4-state LMPC designs (with Phi_w from E)
mpcUncon = DesignUnconstrainedMPC(A, B, Cz, Npred, Wz, Wu, Wdu, E);

mpcInput = DesignInputConstrainedMPC( ...
    A, B, Cz, Npred, Wz, Wu, Wdu, data.us, uMin, uMax, duMin, duMax, E);

mpcSoft = DesignInputSoftConstrainedMPC( ...
    A, B, Cz, Npred, Wz, Wu, Wdu, ...
    data.us, uMin, uMax, data.yss, zMin, zMax, softWeight, duMin, duMax, E);

% Augmented 6-state LMPC designs
Aaug = [A, E; zeros(2, 4), eye(2)];
Baug = [B; zeros(2, 2)];
Caug = [Cz, zeros(2, 2)];

mpcUnconAug = DesignUnconstrainedMPC(Aaug, Baug, Caug, Npred, Wz, Wu, Wdu);

mpcInputAug = DesignInputConstrainedMPC( ...
    Aaug, Baug, Caug, Npred, Wz, Wu, Wdu, data.us, uMin, uMax, duMin, duMax);

mpcSoftAug = DesignInputSoftConstrainedMPC( ...
    Aaug, Baug, Caug, Npred, Wz, Wu, Wdu, ...
    data.us, uMin, uMax, data.yss, zMin, zMax, softWeight, duMin, duMax);

% NMPC (CasADi) & PID controllers
casadiModel = BuildFourTankCasadi(p);
Fdisc       = BuildFourTankDiscreteCasadi(casadiModel, Ts, nSubsteps);
mpcNMPC     = DesignNMPCMultipleShooting(casadiModel, Fdisc, Npred, Wz, Wdu, uMin, uMax);
mpcNMPC.N   = mpcNMPC.Npred;

kp = 50; ti = 20; td = 2;
plainP   = struct('N', Npred, 'Kp', [kp; kp], 'Ti', [inf; inf], 'Td', [0; 0],   'Ts', Ts, 'umin', uMin, 'umax', uMax, 'controllerType', 'P');
plainPI  = struct('N', Npred, 'Kp', [kp; kp], 'Ti', [ti; ti],   'Td', [0; 0],   'Ts', Ts, 'umin', uMin, 'umax', uMax, 'controllerType', 'PI');
plainPID = struct('N', Npred, 'Kp', [kp; kp], 'Ti', [ti; ti],   'Td', [td; td], 'Ts', Ts, 'umin', uMin, 'umax', uMax, 'controllerType', 'PID');

%% 4. Estimator parameter structs
sigmaMeasurement = 0.1;  % [cm]
R = sigmaMeasurement^2 * eye(nz);

rhoFluid   = p(12);
Atank      = p(5:8);
sigmaMass0 = rhoFluid * Atank * 1;
sigmaFlow0 = [2; 2];
sigma_F3   = 1.0;
sigma_F4   = 1.0;

cdekfParams.R       = R;
cdekfParams.P0      = blkdiag(diag(sigmaMass0.^2), diag(sigmaFlow0.^2));
cdekfParams.x0_est  = [data.xss; data.d];
cdekfParams.sigma_a = [zeros(4, 2); sigma_F3, 0; 0, sigma_F4];

augKfParams.Q       = diag([sigma_F3^2, sigma_F4^2]) * Ts;
augKfParams.P0      = blkdiag(diag(sigmaMass0.^2), diag(sigmaFlow0.^2));
augKfParams.x0_est  = zeros(6, 1);

%% Controller + Observer combinations 
controllers = {
    % Non-augmented LMPC (4-state + Phi_w, AugKF) 
    struct('label', 'Unconstrained LMPC (4-st, AugKF)',  'mpcType', 'unconstrained', 'mpc', mpcUncon,    'kfType', 'augkf', 'kf', augKfParams)
    %struct('label', 'Input-constr. LMPC (4-st, AugKF)',  'mpcType', 'input',         'mpc', mpcInput,    'kfType', 'augkf', 'kf', augKfParams)
    %struct('label', 'Soft-constr. LMPC (4-st, AugKF)',   'mpcType', 'soft',          'mpc', mpcSoft,     'kfType', 'augkf', 'kf', augKfParams)

    % Non-augmented LMPC (4-state + Phi_w, CD-EKF) 
    struct('label', 'Unconstrained LMPC (4-st, CD-EKF)', 'mpcType', 'unconstrained', 'mpc', mpcUncon,    'kfType', 'cdekf', 'kf', cdekfParams)
    %struct('label', 'Input-constr. LMPC (4-st, CD-EKF)', 'mpcType', 'input',         'mpc', mpcInput,    'kfType', 'cdekf', 'kf', cdekfParams)
    %struct('label', 'Soft-constr. LMPC (4-st, CD-EKF)',  'mpcType', 'soft',          'mpc', mpcSoft,     'kfType', 'cdekf', 'kf', cdekfParams)

    % Augmented LMPC (6-state offset-free, AugKF) 
    struct('label', 'Unconstrained LMPC (6-st, AugKF)',  'mpcType', 'unconstrained', 'mpc', mpcUnconAug, 'kfType', 'augkf', 'kf', augKfParams)
    %struct('label', 'Input-constr. LMPC (6-st, AugKF)',  'mpcType', 'input',         'mpc', mpcInputAug, 'kfType', 'augkf', 'kf', augKfParams)
    %struct('label', 'Soft-constr. LMPC (6-st, AugKF)',   'mpcType', 'soft',          'mpc', mpcSoftAug,  'kfType', 'augkf', 'kf', augKfParams)

    % Augmented LMPC (6-state offset-free, CD-EKF) 
    struct('label', 'Unconstrained LMPC (6-st, CD-EKF)', 'mpcType', 'unconstrained', 'mpc', mpcUnconAug, 'kfType', 'cdekf', 'kf', cdekfParams)
    %struct('label', 'Input-constr. LMPC (6-st, CD-EKF)', 'mpcType', 'input',         'mpc', mpcInputAug, 'kfType', 'cdekf', 'kf', cdekfParams)
    %struct('label', 'Soft-constr. LMPC (6-st, CD-EKF)',  'mpcType', 'soft',          'mpc', mpcSoftAug,  'kfType', 'cdekf', 'kf', cdekfParams)

    % NMPC (CD-EKF) & PIDs 
    struct('label', 'NMPC (CD-EKF)',                     'mpcType', 'nmpc',          'mpc', mpcNMPC,     'kfType', 'cdekf', 'kf', cdekfParams)
    %struct('label', 'P (CD-EKF)',                        'mpcType', 'pid',           'mpc', plainP,      'kfType', 'cdekf', 'kf', cdekfParams)
    struct('label', 'PI (CD-EKF)',                       'mpcType', 'pid',           'mpc', plainPI,     'kfType', 'cdekf', 'kf', cdekfParams)
    %struct('label', 'PID (CD-EKF)',                      'mpcType', 'pid',           'mpc', plainPID,    'kfType', 'cdekf', 'kf', cdekfParams)
};


%% Augmented 6-state CD-EKF tuning (4 tank masses + 2 disturbances)

sigmaMeasurement = 0.1;  % [cm]
R = sigmaMeasurement^2 * eye(nz);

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

%% Time vector, references (45 min total)

t    = (0:Ts:45*60)';
Nt   = numel(t);
tExt = (0:Ts:(45*60 + Npred*Ts))';

% Suite 1: 45-minute stepped setpoint sequence
%   Tank 1: 20 cm (0-10 min), 30 cm (10-30 min), 20 cm (30-45 min)
%   Tank 2: 30 cm (0-15 min), 35 cm (15-25 min), 25 cm (25-40 min), 30 cm (40-45 min)
zRefSequence = zeros(2, Nt);
offset_h1 = data.yss(1) - 20;
zRefSequence(1, t <  10*60)             = 20 + offset_h1;
zRefSequence(1, t >= 10*60 & t < 30*60) = 30 + offset_h1;
zRefSequence(1, t >= 30*60)             = 20 + offset_h1;

offset_h2 = data.yss(2) - 30;
zRefSequence(2, t <  15*60)             = 30 + offset_h2;
zRefSequence(2, t >= 15*60 & t < 25*60) = 35 + offset_h2;
zRefSequence(2, t >= 25*60 & t < 40*60) = 25 + offset_h2;
zRefSequence(2, t >= 40*60)             = 30 + offset_h2;

% Suite 2: Constant setpoint with a step change in disturbances F3 and F4
zRefConstant = repmat(data.yss, 1, Nt);
dStep        = zeros(2, Nt);
dStep(1, t >= 10*60) =  10;   % +10 cm^3/s step in F3 at 10 min
dStep(2, t >= 25*60) =  -5;   %  -5 cm^3/s step in F4 at 25 min


%% Define both test suites (all nonlinear plant + CD-EKF)

suites = {
    struct('name', 'Stepped reference tracking (nominal disturbances)', ...
           'zRef', zRefSequence, 'dStep', zeros(2, Nt))
    struct('name', 'Constant setpoint with disturbance step', ...
           'zRef', zRefConstant, 'dStep', dStep)
};

%% Run all scenarios and plot

for sIdx = 1:numel(suites)
    suite      = suites{sIdx};
    nCtrl      = numel(controllers);
    simResults = cell(1, nCtrl);
    labels     = cell(1, nCtrl);

    for cIdx = 1:nCtrl
        ctrl = controllers{cIdx};

        cfg = struct();
        cfg.xss              = data.xss;
        cfg.us               = data.us;
        cfg.ds               = data.d;
        cfg.yss              = data.yss;
        cfg.zss              = data.yss;
        cfg.Adisc            = A;
        cfg.Bdisc            = B;
        cfg.Cdisc            = Cz;
        cfg.Cz               = Cz;
        cfg.Edisc            = E;
        cfg.R                = R;
        cfg.seed             = 1;
        
        cfg.kf               = ctrl.kf;
        cfg.ubar             = zeros(nu, 1);
        cfg.useEstimatedDist = true;
        cfg.dStep            = suite.dStep;

        if any(strcmpi(ctrl.mpcType, {'nmpc', 'pid'}))
            cfg.r = suite.zRef;
        else
            cfg.r = suite.zRef - data.yss;
        end

        simOut = SimulateClosedLoop( ...
            t, data.xss, p, 'nonlinear', ctrl.kfType, 'fixed', ...
            ctrl.mpc, ctrl.mpcType, cfg);


        simResults{cIdx} = simOut;
        labels{cIdx}     = ctrl.label;
    end

    PlotSuiteOverlay(simResults, labels, suite.name);
    PlotTrackingHistograms(simResults, labels, suite.name);
    PrintPerformanceMetrics(simResults, labels, suite.name);

end

%% Local plotting helpers

function PlotSuiteOverlay(simResults, labels, suiteTitle)
    tMin  = simResults{1}.t(:) / 60;
    nRuns = numel(simResults);

    figure('Color', 'w');

    for i = 1:2
        subplot(3, 2, i);
        hold on;
        for r = 1:nRuns
            plot(tMin, simResults{r}.z(i, :), 'LineWidth', 1.3);
        end
        stairs(tMin, simResults{1}.zRef(i, :), 'k--', 'LineWidth', 1.2);
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]', i));
        if i == 1
            legend([labels, {'Reference'}], 'Location', 'best');
        end
        grid on;
    end

    for i = 1:2
        subplot(3, 2, 2 + i);
        hold on;
        for r = 1:nRuns
            stairs(tMin(1:end-1), simResults{r}.u(i, :), 'LineWidth', 1.2);
        end
        xlabel('Time [min]');
        ylabel(sprintf('F_%d [cm^3/s]', i));
        grid on;
    end

    for i = 1:2
        subplot(3, 2, 4 + i);
        hold on;
        plot(tMin, simResults{1}.d(i, :), 'k-', 'LineWidth', 1.4);
        for r = 1:nRuns
            plot(tMin, simResults{r}.dHat(i, :), '--', 'LineWidth', 1.1);
        end
        xlabel('Time [min]');
        ylabel(sprintf('F_%d [cm^3/s]', i + 2));
        grid on;
    end

    sgtitle(sprintf('Nonlinear plant: %s', suiteTitle));
end

function PlotTrackingHistograms(simResults, labels, suiteTitle)
    nRuns = numel(simResults);
    edges = -15:0.1:15;

    palette = [0.27, 0.35, 0.85;
               0.65, 0.12, 0.12;
               0.08, 0.55, 0.25;
               0.85, 0.45, 0.10;
               0.48, 0.22, 0.65];

    figure('Color', 'w');
    tl = tiledlayout(nRuns, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    for r = 1:nRuns
        simOut = simResults{r};
        col    = palette(mod(r - 1, size(palette, 1)) + 1, :);

        errVec = reshape(simOut.zRef - simOut.z, [], 1);
        duVec  = reshape(diff(simOut.u, 1, 2), [], 1);

        ax1 = nexttile(2 * r - 1);
        histogram(ax1, errVec, edges, ...
                  'FaceColor', col, 'FaceAlpha', 0.78, ...
                  'EdgeColor', 'k', 'EdgeAlpha', 0.35, 'LineWidth', 0.4);
        xlim(ax1, [-6, 6]);
        xticks(ax1, -6:2:6);
        ylabel(ax1, 'Frequency');
        title(ax1, sprintf('%s — Tracking error', labels{r}));
        grid(ax1, 'on');
        box(ax1, 'on');
        if r == nRuns
            xlabel(ax1, 'Level [cm]');
        end

        ax2 = nexttile(2 * r);
        histogram(ax2, duVec, edges, ...
                  'FaceColor', col, 'FaceAlpha', 0.78, ...
                  'EdgeColor', 'k', 'EdgeAlpha', 0.35, 'LineWidth', 0.4);
        xlim(ax2, [-15, 15]);
        xticks(ax2, -15:2:15);
        title(ax2, sprintf('%s — MV rate of change', labels{r}));
        grid(ax2, 'on');
        box(ax2, 'on');
        if r == nRuns
            xlabel(ax2, 'Flow [cm^3/s]');
        end
    end

    title(tl, suiteTitle);
end

function PrintPerformanceMetrics(simResults, labels, suiteTitle)
    fprintf('\n=== Performance criteria: %s ===\n', suiteTitle);
    fprintf('%-22s %12s %12s %12s\n', 'Controller', 'NISE', 'NIAE', 'NISdU');
    fprintf('%s\n', repmat('-', 1, 61));

    for r = 1:numel(simResults)
        simOut = simResults{r};

        e  = simOut.zRef - simOut.z;   % [nz x N]
        du = diff(simOut.u, 1, 2);     % [nu x (M - 1)]

        nise  = mean(sum(e.^2, 1));
        niae  = mean(sum(abs(e), 1));
        nisdu = mean(sum(du.^2, 1));

        fprintf('%-22s %12.4f %12.4f %12.4f\n', ...
                labels{r}, nise, niae, nisdu);
    end
end

clear;
clc;
close all;

%% Load linearized model data and operating point

modelDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'data');
data     = load(fullfile(modelDir, 'linearModel.mat'));
idData   = load(fullfile(modelDir, 'identifiedModelSS.mat'));

A  = data.Adisc;
B  = data.Bdisc;
Cz = data.Cdisc;
E  = data.Edisc;
Ts = data.Ts;
p  = data.p;

nx = size(A, 1);
nu = size(B, 2);
nz = size(Cz, 1);
nd = numel(data.d);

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

% Augmented 6-state LMPC designs (Identified Model)
AaugId = [idData.Adisc, idData.Edisc; zeros(nd, nx), eye(nd)];
BaugId = [idData.Bdisc; zeros(nd, nu)];
CaugId = [idData.Cdisc, zeros(nz, nd)];

mpcUnconId = DesignUnconstrainedMPC(AaugId, BaugId, CaugId, Npred, Wz, Wu, Wdu);
mpcInputId = DesignInputConstrainedMPC( ...
    AaugId, BaugId, CaugId, Npred, Wz, Wu, Wdu, idData.us, uMin, uMax, duMin, duMax);
mpcSoftId  = DesignInputSoftConstrainedMPC( ...
    AaugId, BaugId, CaugId, Npred, Wz, Wu, Wdu, ...
    idData.us, uMin, uMax, idData.yss, zMin, zMax, softWeight, duMin, duMax);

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
    %struct('label', 'Unconstrained LMPC (4-st, AugKF)',  'mpcType', 'unconstrained', 'mpc', mpcUncon,    'kfType', 'augkf', 'kf', augKfParams, 'model', data)
    %struct('label', 'Input-constr. LMPC (4-st, AugKF)',  'mpcType', 'input',         'mpc', mpcInput,    'kfType', 'augkf', 'kf', augKfParams, 'model', data)
    %struct('label', 'Soft-constr. LMPC (4-st, AugKF)',   'mpcType', 'soft',          'mpc', mpcSoft,     'kfType', 'augkf', 'kf', augKfParams, 'model', data)

    % Non-augmented LMPC (4-state + Phi_w, CD-EKF) 
    %struct('label', 'Unconstrained LMPC (4-st, CD-EKF)', 'mpcType', 'unconstrained', 'mpc', mpcUncon,    'kfType', 'cdekf', 'kf', cdekfParams, 'model', data)
    %struct('label', 'Input-constr. LMPC (4-st, CD-EKF)', 'mpcType', 'input',         'mpc', mpcInput,    'kfType', 'cdekf', 'kf', cdekfParams, 'model', data)
    %struct('label', 'Soft-constr. LMPC (4-st, CD-EKF)',  'mpcType', 'soft',          'mpc', mpcSoft,     'kfType', 'cdekf', 'kf', cdekfParams, 'model', data)

    % Augmented LMPC (6-state offset-free, AugKF) 
    struct('label', 'Unconstrained LMPC (6-st, AugKF)',  'mpcType', 'unconstrained', 'mpc', mpcUnconAug, 'kfType', 'augkf', 'kf', augKfParams, 'model', data)
    %struct('label', 'Input-constr. LMPC (6-st, AugKF)',  'mpcType', 'input',         'mpc', mpcInputAug, 'kfType', 'augkf', 'kf', augKfParams, 'model', data)
    %struct('label', 'Soft-constr. LMPC (6-st, AugKF)',   'mpcType', 'soft',          'mpc', mpcSoftAug,  'kfType', 'augkf', 'kf', augKfParams, 'model', data)
    
    % Identified Model (6-state Augmented LMPC, AugKF)
    %struct('label', 'Unconstrained LMPC (Identified, AugKF)',   'mpcType', 'unconstrained', 'mpc', mpcUnconId,  'kfType', 'augkf', 'kf', augKfParams, 'model', idData)
    %struct('label', 'Input-constr. LMPC (ID, AugKF)',   'mpcType', 'input',         'mpc', mpcInputId,  'kfType', 'augkf', 'kf', augKfParams, 'model', idData)
    %struct('label', 'Soft-constr. LMPC (ID, AugKF)',    'mpcType', 'soft',          'mpc', mpcSoftId,   'kfType', 'augkf', 'kf', augKfParams, 'model', idData)

    % Augmented LMPC (6-state, CD-EKF) 
    %struct('label', 'Unconstrained LMPC (6-st, CD-EKF)', 'mpcType', 'unconstrained', 'mpc', mpcUnconAug, 'kfType', 'cdekf', 'kf', cdekfParams, 'model', data)
    %struct('label', 'Input-constr. LMPC (6-st, CD-EKF)', 'mpcType', 'input',         'mpc', mpcInputAug, 'kfType', 'cdekf', 'kf', cdekfParams, 'model', data)
    %struct('label', 'Soft-constr. LMPC (6-st, CD-EKF)',  'mpcType', 'soft',          'mpc', mpcSoftAug,  'kfType', 'cdekf', 'kf', cdekfParams, 'model', data)

    % NMPC (CD-EKF) & PIDs 
    %struct('label', 'NMPC (CD-EKF)',                     'mpcType', 'nmpc',          'mpc', mpcNMPC,     'kfType', 'cdekf', 'kf', cdekfParams, 'model', data)
    %struct('label', 'P (CD-EKF)',                        'mpcType', 'pid',           'mpc', plainP,      'kfType', 'cdekf', 'kf', cdekfParams, 'model', data)
    %struct('label', 'PI (CD-EKF)',                       'mpcType', 'pid',           'mpc', plainPI,     'kfType', 'cdekf', 'kf', cdekfParams, 'model', data)
    %struct('label', 'PID (CD-EKF)',                     'mpcType', 'pid',           'mpc', plainPID,    'kfType', 'cdekf', 'kf', cdekfParams, 'model', data)
};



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


%% Define test scenarios

scenarios = {
    struct('name', 'Stepped reference tracking (linear plant)', ...
           'plantType', 'linear', 'distType', 'piecewise', ...
           'zRef', zRefSequence, 'dStep', zeros(2, Nt))
    struct('name', 'Constant setpoint with disturbance step', ...
           'plantType', 'linear', 'distType', 'piecewise', ...
           'zRef', zRefConstant, 'dStep', dStep)
    struct('name', 'Stepped reference tracking (nominal disturbances)', ...
           'plantType', 'nonlinear', 'distType', 'piecewise', ...
           'zRef', zRefSequence, 'dStep', zeros(2, Nt))
    struct('name', 'Constant setpoint with disturbance step', ...
           'plantType', 'nonlinear', 'distType', 'piecewise', ...
           'zRef', zRefConstant, 'dStep', dStep)
    % Example with stochastic/piecewise disturbances:
    % struct('name', 'Stepped reference tracking (piecewise disturbances)', ...
    %        'plantType', 'nonlinear', 'distType', 'piecewise', ...
    %        'zRef', zRefSequence, 'dStep', zeros(2, Nt))
};

%% Controllers for which movies will be rendered
movieLabels = {
    %'Soft-constr. LMPC (6-st, AugKF)'
    %'NMPC (CD-EKF)'
    %'Unconstrained LMPC (6-st, AugKF)'
    %'PI (CD-EKF)'
};
movieDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figs', 'Problem11');
pastMinutes = 1.5;
frameStep = 3;
%% Run all scenarios and plot

for sIdx = 1:numel(scenarios)
    scenario   = scenarios{sIdx};
    nCtrl      = numel(controllers);
    simResults = cell(1, nCtrl);
    labels     = cell(1, nCtrl);

    for cIdx = 1:nCtrl
        ctrl = controllers{cIdx};
        m    = ctrl.model;

        cfg = struct();
        cfg.xss              = m.xss;
        cfg.us               = m.us;
        cfg.ds               = m.d;
        cfg.yss              = m.yss;
        cfg.zss              = m.yss;
        cfg.Adisc            = m.Adisc;
        cfg.Bdisc            = m.Bdisc;
        cfg.Cdisc            = m.Cdisc;
        cfg.Cz               = m.Cdisc;
        cfg.Edisc            = m.Edisc;
        cfg.R                = R;
        cfg.seed             = 1;

        cfg.kf               = ctrl.kf;
        cfg.ubar             = zeros(nu, 1);
        cfg.useEstimatedDist = true;
        cfg.dStep            = scenario.dStep;

        if any(strcmpi(ctrl.mpcType, {'nmpc', 'pid'}))
            cfg.r = scenario.zRef;
        else
            cfg.r = scenario.zRef - m.yss;
        end

        simOut = SimulateClosedLoop( ...
                t, data.xss, p, scenario.plantType, ctrl.kfType, scenario.distType, ...
                ctrl.mpc, ctrl.mpcType, cfg);


        simResults{cIdx} = simOut;
        labels{cIdx}     = ctrl.label;
        
        % if ismember(ctrl.label, movieLabels) && ~strcmpi(ctrl.mpcType, 'pid')
        %     rawName    = sprintf('%s_%s_%s', scenario.plantType, scenario.name, ctrl.label);
        %     safeName   = regexprep(lower(regexprep(rawName, '[^a-zA-Z0-9]+', '_')), '^_|_$', '');
        %     moviePath  = fullfile(movieDir, [safeName, '.mp4']);
        %     movieTitle = sprintf('%s (%s plant) — %s', ctrl.label, scenario.plantType, scenario.name);
        % 
        %     MakeMPCMovie(simOut, {ctrl.label}, moviePath, movieTitle, pastMinutes, frameStep);
        % end


    end
    
    % Filter active controllers matching movieLabels
    isMovieCtrl = ismember(labels, movieLabels);
    if any(isMovieCtrl)
        rawName    = sprintf('%s_%s_comparison', scenario.plantType, scenario.name);
        safeName   = regexprep(lower(regexprep(rawName, '[^a-zA-Z0-9]+', '_')), '^_|_$', '');
        moviePath  = fullfile(movieDir, [safeName, '.mp4']);
        movieTitle = sprintf('%s plant — %s', ...
            [upper(scenario.plantType(1)), lower(scenario.plantType(2:end))], scenario.name);

        MakeMPCMovie(simResults(isMovieCtrl), labels(isMovieCtrl), moviePath, movieTitle, 1.5, 3);
    end

    PlotSuiteOverlay(simResults, labels, scenario.name, scenario.plantType);
    PlotTrackingHistograms(simResults, labels, scenario.name);
    PrintPerformanceMetrics(simResults, labels, scenario.name);
end

%% Local plotting helpers
function PrintPerformanceMetrics(simResults, labels, suiteTitle)
    fprintf('\n=== Performance criteria: %s ===\n', suiteTitle);
    fprintf('%-34s %12s %12s %12s\n', 'Controller', 'NISE', 'NIAE', 'NISdU');
    fprintf('%s\n', repmat('-', 1, 73));

    for r = 1:numel(simResults)
        simOut = simResults{r};

        e  = simOut.zRef - simOut.z;   % [nz x N]
        du = diff(simOut.u, 1, 2);     % [nu x (M - 1)]

        nise  = mean(sum(e.^2, 1));
        niae  = mean(sum(abs(e), 1));
        nisdu = mean(sum(du.^2, 1));

        fprintf('%-34s %12.4f %12.4f %12.4f\n', ...
                labels{r}, nise, niae, nisdu);
    end
end
function PlotSuiteOverlay(simResults, labels, suiteTitle, plantType)
    if nargin < 4 || isempty(plantType)
        plantType = 'nonlinear';
    end

    tMin  = simResults{1}.t(:) / 60;
    nRuns = numel(simResults);

    % Bright, high-contrast 6-color palette
        % Bright, high-contrast 8-color palette
    palette = [0.00, 0.45, 0.90;   % 1. Bright Blue
               0.90, 0.22, 0.21;   % 2. Bright Red
               0.00, 0.70, 0.35;   % 3. Bright Emerald
               0.98, 0.55, 0.00;   % 4. Bright Orange
               0.62, 0.25, 0.88;   % 5. Bright Purple
               0.00, 0.72, 0.85;   % 6. Bright Cyan
               0.88, 0.15, 0.62;   % 7. Bright Magenta 
               0.48, 0.33, 0.18];  % 8. Warm Brown 


    fig = figure('Color', 'w', 'Position', [80, 60, 1100, 760]);
    tl  = tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % Row 1: Controlled outputs h1, h2
    hLines = gobjects(1, nRuns + 1);
    for i = 1:2
        ax = nexttile(i);
        hold(ax, 'on');
        for r = 1:nRuns
            col = palette(mod(r - 1, size(palette, 1)) + 1, :);
            pRun = plot(ax, tMin, simResults{r}.z(i, :), 'Color', col, 'LineWidth', 1.4);
            if i == 1
                hLines(r) = pRun;
            end
        end
        pRef = stairs(ax, tMin, simResults{1}.zRef(i, :), 'k--', 'LineWidth', 1.3);
        if i == 1
            hLines(end) = pRef;
        end
        ylabel(ax, sprintf('h_%d [cm]', i));
        grid(ax, 'on');
        box(ax, 'on');
    end

    % Row 2: Manipulated inputs F1, F2
    for i = 1:2
        ax = nexttile(2 + i);
        hold(ax, 'on');
        for r = 1:nRuns
            col = palette(mod(r - 1, size(palette, 1)) + 1, :);
            stairs(ax, tMin(1:end-1), simResults{r}.u(i, :), 'Color', col, 'LineWidth', 1.3);
        end
        ylabel(ax, sprintf('F_%d [cm^3/s]', i));
        grid(ax, 'on');
        box(ax, 'on');
    end

    % Row 3: True & estimated disturbances F3, F4
    for i = 1:2
        ax = nexttile(4 + i);
        hold(ax, 'on');
        plot(ax, tMin, simResults{1}.d(i, :), 'k-', 'LineWidth', 0.9);
        for r = 1:nRuns
            col = palette(mod(r - 1, size(palette, 1)) + 1, :);
            plot(ax, tMin, simResults{r}.dHat(i, :), '-', 'Color', col, 'LineWidth', 1.3);
        end
        xlabel(ax, 'Time [min]');
        ylabel(ax, sprintf('F_%d [cm^3/s]', i + 2));
        grid(ax, 'on');
        box(ax, 'on');
    end


    % Shared horizontal legend across the top
    lgd = legend(hLines, [labels, {'Reference / True d'}], ...
                 'Orientation', 'horizontal', ...
                 'NumColumns', min(nRuns + 1, 3), ...
                 'FontSize', 9.5);
    lgd.Layout.Tile = 'north';

    plantLabel = [upper(plantType(1)), lower(plantType(2:end))];
    title(tl, sprintf('%s plant: %s', plantLabel, suiteTitle), 'FontWeight', 'bold');

    ExportControllerFig(fig, ['overlay_', suiteTitle]);
end

function PlotTrackingHistograms(simResults, labels, suiteTitle)
    nRuns = numel(simResults);
    edges = -15:0.1:15;


    palette = [0.00, 0.45, 0.90;   % 1. Bright Blue
               0.90, 0.22, 0.21;   % 2. Bright Red
               0.00, 0.70, 0.35;   % 3. Bright Emerald
               0.98, 0.55, 0.00;   % 4. Bright Orange
               0.62, 0.25, 0.88;   % 5. Bright Purple
               0.00, 0.72, 0.85;   % 6. Bright Cyan
               0.88, 0.15, 0.62;   % 7. Bright Magenta 
               0.48, 0.33, 0.18];  % 8. Warm Brown 


    figHeight = max(550, 155 * nRuns);
    fig = figure('Color', 'w', 'Position', [100, 50, 1000, figHeight]);
    tl  = tiledlayout(nRuns, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    for r = 1:nRuns
        simOut = simResults{r};
        col    = palette(mod(r - 1, size(palette, 1)) + 1, :);

        errVec = reshape(simOut.zRef - simOut.z, [], 1);
        duVec  = reshape(diff(simOut.u, 1, 2), [], 1);

        ax1 = nexttile(2 * r - 1);
        histogram(ax1, errVec, edges, ...
                  'FaceColor', col, 'FaceAlpha', 0.85, ...
                  'EdgeColor', 'k', 'EdgeAlpha', 0.30, 'LineWidth', 0.4);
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
                  'FaceColor', col, 'FaceAlpha', 0.85, ...
                  'EdgeColor', 'k', 'EdgeAlpha', 0.30, 'LineWidth', 0.4);
        xlim(ax2, [-15, 15]);
        xticks(ax2, -15:2:15);
        title(ax2, sprintf('%s — MV rate of change', labels{r}));
        grid(ax2, 'on');
        box(ax2, 'on');
        if r == nRuns
            xlabel(ax2, 'Flow [cm^3/s]');
        end
    end

    title(tl, suiteTitle, 'FontWeight', 'bold');

    ExportControllerFig(fig, ['histograms_', suiteTitle]);
end

function ExportControllerFig(fig, rawName)
    projectRoot = fileparts(fileparts(mfilename('fullpath')));
    outDir      = fullfile(projectRoot, 'figs', 'ControllerPerf');
    if ~exist(outDir, 'dir')
        mkdir(outDir);
    end

    safeName = lower(regexprep(rawName, '[^a-zA-Z0-9]+', '_'));
    safeName = regexprep(safeName, '^_|_$', '');

    exportgraphics(fig, fullfile(outDir, [safeName, '.pdf']), 'ContentType', 'vector');
    exportgraphics(fig, fullfile(outDir, [safeName, '.png']), 'Resolution', 300);
end




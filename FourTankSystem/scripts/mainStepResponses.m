clear;
clc;
close all;

%% Parameters

p = FourTankStandardParams();

%% Steady-state operating point

[us,d] = FourTankOperatingInputs();

% Initial guess
xs0 = [12000;9000;5000;2500];

% Find steady-state masses
xss = fsolve(@ModifiedFourTankSystemWrap, xs0, [], us, p, d);

hss = FourTankSystemLevels(xss,p);

% Steady-state measurements
yss = FourTankSystemSensor(xss, p);
zss = FourTankSystemOutput(xss, p);

fprintf('Steady-state levels:\n');
disp(yss);

fprintf('Steady-state masses:\n');
disp(xss);

%% Simulation settings

tend = 20*60;     % [s]

stepSizes = [0.10 0.25 0.50];

%% Simulate steps in F1

[T10_F1, X10_F1, H10_F1] = simulateStep(us, xss, p, 0.10, 1, tend, d);

[T25_F1, X25_F1, H25_F1] = simulateStep(us, xss, p, 0.25, 1, tend, d);

[T50_F1, X50_F1, H50_F1] = simulateStep(us, xss, p, 0.50, 1, tend, d);


% Plots

figure("Color","w");

for i = 1:2

    subplot(2,1,i)

    plot(T10_F1/60, H10_F1(:,i), 'LineWidth', 1.2)
    hold on

    plot(T25_F1/60, H25_F1(:,i), 'LineWidth', 1.2)
    plot(T50_F1/60, H50_F1(:,i), 'LineWidth', 1.2)

    xlabel('Time [min]')
    ylabel(sprintf('h_%d [cm]', i))

    legend('10%', '25%', '50%')
    grid on

end

sgtitle('Nonlinear step responses F_1')

% Initial steady-state levels
h0 = hss(:)';

% Input step magnitudes
dF1_10 = 0.10 * us(1);
dF1_25 = 0.25 * us(1);
dF1_50 = 0.50 * us(1);

% Normalize responses
S10_F1 = (H10_F1 - h0) / dF1_10;
S25_F1 = (H25_F1 - h0) / dF1_25;
S50_F1 = (H50_F1 - h0) / dF1_50;

% Plot normalized responses
figure("Color","w");

for i = 1:2

    subplot(2,1,i)

    plot(T10_F1/60, S10_F1(:,i), 'LineWidth', 1.2)
    hold on

    plot(T25_F1/60, S25_F1(:,i), 'LineWidth', 1.2)
    plot(T50_F1/60, S50_F1(:,i), 'LineWidth', 1.2)

    xlabel('Time [min]')
    ylabel(sprintf('Normalized response S_{%d1}',i))

    legend('10% step','25% step','50% step', ...
           'Location','best')

    grid on

end

sgtitle('Normalized nonlinear step responses F_1')

%% Simulate steps in F2

[T10_F2, X10_F2, H10_F2] = simulateStep(us, xss, p, 0.10, 2, tend, d);

[T25_F2, X25_F2, H25_F2] = simulateStep(us, xss, p, 0.25, 2, tend, d);

[T50_F2, X50_F2, H50_F2] = simulateStep(us, xss, p, 0.50, 2, tend, d);

% PLots

figure("Color","w");

for i = 1:2

    subplot(2,1,i)
    

    plot(T10_F2/60, H10_F2(:,i), 'LineWidth', 1.2)
    hold on

    plot(T25_F2/60, H25_F2(:,i), 'LineWidth', 1.2)
    plot(T50_F2/60, H50_F2(:,i), 'LineWidth', 1.2)

    xlabel('Time [min]')
    ylabel(sprintf('h_%d [cm]', i))

    legend('10%', '25%', '50%')

    grid on

end

sgtitle('Nonlinear step responses F_2')

% Initial steady-state levels
h0 = hss(:)';

% Input step magnitudes
dF2_10 = 0.10 * us(2);
dF2_25 = 0.25 * us(2);
dF2_50 = 0.50 * us(2);

% Normalize responses
S10_F2 = (H10_F2 - h0) / dF2_10;
S25_F2 = (H25_F2 - h0) / dF2_25;
S50_F2 = (H50_F2 - h0) / dF2_50;

% Plot normalized responses
figure("Color","w");

for i = 1:2

    subplot(2,1,i)

    plot(T10_F2/60, S10_F2(:,i), 'LineWidth', 1.2)
    hold on

    plot(T25_F2/60, S25_F2(:,i), 'LineWidth', 1.2)
    plot(T50_F2/60, S50_F2(:,i), 'LineWidth', 1.2)

    xlabel('Time [min]')
    ylabel(sprintf('Normalized response S_{%d2}',i))

    legend('10% step','25% step','50% step', ...
           'Location','best')

    grid on

end

sgtitle('Normalized nonlinear step responses F_2')


%% With process and measurement noise

dMean = d;

Ts = 1;

%% Noise levels

% Standard deviation of process noise [cm^3/s]
sigmaProcess_low    = 1;
sigmaProcess_medium = 5;
sigmaProcess_high   = 10;

% Standard deviation of measurement noise [cm]
sigmaMeasurement_low    = 0.02;
sigmaMeasurement_medium = 0.10;
sigmaMeasurement_high   = 0.30;

rng(1);

% Initial steady-state output
y0 = yss(:)';

% Actual input step magnitudes
dF1_10 = 0.10 * us(1);
dF1_25 = 0.25 * us(1);
dF1_50 = 0.50 * us(1);

%% Simulate steps in F1

noiseNames = {'Low noise','Medium noise','High noise'};

sigmaProcess = [sigmaProcess_low ...
                sigmaProcess_medium ...
                sigmaProcess_high];

sigmaMeasurement = [sigmaMeasurement_low ...
                    sigmaMeasurement_medium ...
                    sigmaMeasurement_high];

for n = 1:3

    % Simulate 10% step

    [T10,X10,H10,Y10,D10] = simulateStepNoise( ...
        us, xss, p, ...
        0.10, 1, tend, dMean, Ts, ...
        sigmaProcess(n), sigmaMeasurement(n));
    
    T10_F1_noise{n} = T10;
    S10_F1_noise{n} = (Y10 - y0) / dF1_10;


    % Simulate 25% step

    [T25,X25,H25,Y25,D25] = simulateStepNoise( ...
        us, xss, p, ...
        0.25, 1, tend, dMean, Ts, ...
        sigmaProcess(n), sigmaMeasurement(n));

    % Simulate 50% step

    [T50,X50,H50,Y50,D50] = simulateStepNoise( ...
        us, xss, p, ...
        0.50, 1, tend, dMean, Ts, ...
        sigmaProcess(n), sigmaMeasurement(n));

    % Plot measured responses

    figure("Color","w");

    for i = 1:2

        subplot(2,1,i)

        plot(T10/60,Y10(:,i),'LineWidth',1.0)
        hold on

        plot(T25/60,Y25(:,i),'LineWidth',1.0)
        plot(T50/60,Y50(:,i),'LineWidth',1.0)

        xlabel('Time [min]')
        ylabel(sprintf('y_%d [cm]',i))

        legend('10%','25%','50%','Location','best')

        grid on

    end

    sgtitle(sprintf('F_1 step responses - %s',noiseNames{n}));

    % Normalize measured responses
    S10 = (Y10 - y0) / dF1_10;
    S25 = (Y25 - y0) / dF1_25;
    S50 = (Y50 - y0) / dF1_50;

    % Plot normalized responses
    figure("Color","w");

    for i = 1:2

        subplot(2,1,i)

        plot(T10/60, S10(:,i), 'LineWidth', 1.0)
        hold on

        plot(T25/60, S25(:,i), 'LineWidth', 1.0)
        plot(T50/60, S50(:,i), 'LineWidth', 1.0)

        xlabel('Time [min]')
        ylabel(sprintf('Normalized response S_{%d1}',i))

        legend('10% step','25% step','50% step', ...
               'Location','best')

        grid on

    end

    sgtitle(sprintf('Normalized F_1 responses - %s', ...
                    noiseNames{n}));

end


%% Simulate steps in F2

% Initial steady-state output
y0 = yss(:)';

% Actual input step magnitudes
dF2_10 = 0.10 * us(2);
dF2_25 = 0.25 * us(2);
dF2_50 = 0.50 * us(2);

for n = 1:3

    % Simulate 10% step

    [T10,X10,H10,Y10,D10] = simulateStepNoise( ...
        us, xss, p, ...
        0.10, 2, tend, dMean, Ts, ...
        sigmaProcess(n), sigmaMeasurement(n));
    
    T10_F2_noise{n} = T10;
    S10_F2_noise{n} = (Y10 - y0) / dF2_10;

    % Simulate 25% step

    [T25,X25,H25,Y25,D25] = simulateStepNoise( ...
        us, xss, p, ...
        0.25, 2, tend, dMean, Ts, ...
        sigmaProcess(n), sigmaMeasurement(n));

    % Simulate 50% step

    [T50,X50,H50,Y50,D50] = simulateStepNoise( ...
        us, xss, p, ...
        0.50, 2, tend, dMean, Ts, ...
        sigmaProcess(n), sigmaMeasurement(n));

    % Plot measured responses

    figure("Color","w");

    for i = 1:2

        subplot(2,1,i)

        plot(T10/60,Y10(:,i),'LineWidth',1.0)
        hold on

        plot(T25/60,Y25(:,i),'LineWidth',1.0)
        plot(T50/60,Y50(:,i),'LineWidth',1.0)

        xlabel('Time [min]')
        ylabel(sprintf('y_%d [cm]',i))

        legend('10%','25%','50%','Location','best')

        grid on

    end

    sgtitle(sprintf('F_2 step responses - %s',noiseNames{n}));


    % Normalize measured responses
    S10 = (Y10 - y0) / dF2_10;
    S25 = (Y25 - y0) / dF2_25;
    S50 = (Y50 - y0) / dF2_50;

    % Plot normalized responses
    figure("Color","w");

    for i = 1:2

        subplot(2,1,i)

        plot(T10/60, S10(:,i), 'LineWidth', 1.0)
        hold on

        plot(T25/60, S25(:,i), 'LineWidth', 1.0)
        plot(T50/60, S50(:,i), 'LineWidth', 1.0)

        xlabel('Time [min]')
        ylabel(sprintf('Normalized response S_{%d2}',i))

        legend('10% step','25% step','50% step', ...
               'Location','best')

        grid on

    end

    sgtitle(sprintf('Normalized F_2 responses - %s', ...
                    noiseNames{n}));

end

%% Identification from normalized steps

% close all;
%% Parameter Estimation via PEM (Dynamic KF)

% Initial guess and physical bounds for theta = [gamma1; gamma2; T1; T2; T3; T4]
theta0 = [0.5; 0.5; 60; 60; 60; 60];
lb     = [0.01; 0.01; 1; 1; 1; 1];      % Valve splits > 0, time constants > 1 s
ub     = [0.99; 0.99; 1000; 1000; 1000; 1000];

n = 1; % 1 = Low, 2 = Medium, 3 = High noise
t_id      = T10_F1_noise{n};
S1_id     = S10_F1_noise{n};
S2_id     = S10_F2_noise{n};
dF1_id    = dF1_10;
dF2_id    = dF2_10;
sigProc   = sigmaProcess(n);      
sigMeas   = sigmaMeasurement(n);  


% Define objective function handle and run fmincon
objFun = @(theta) V_ML_DynamicKF_step(theta, t_id, S1_id, S2_id, dF1_id, dF2_id, sigProc, sigMeas, p);

options = optimoptions('fmincon', ...
    'Display', 'iter', ...
    'Algorithm', 'interior-point', ...
    'OptimalityTolerance', 1e-8, ...
    'StepTolerance', 1e-8);

[theta_hat, V_min] = fmincon(objFun, theta0, [], [], [], [], lb, ub, [], options);

%% 4. Reconstruct the identified transfer function matrix G(s)
g1 = theta_hat(1);  g2 = theta_hat(2);
T1 = theta_hat(3);  T2 = theta_hat(4);
T3 = theta_hat(5);  T4 = theta_hat(6);
A1 = p(5);          A2 = p(6);

s = tf('s');
G = [ (g1*T1/A1)/(1 + T1*s),                  ((1 - g2)*T1/A1)/((1 + T1*s)*(1 + T3*s));
      ((1 - g1)*T2/A2)/((1 + T2*s)*(1 + T4*s)), (g2*T2/A2)/(1 + T2*s) ];

disp('Identified parameters [gamma1, gamma2, T1, T2, T3, T4]:');
disp(theta_hat');
disp('Identified Transfer Function G(s):');
G
%% 1. Build the actual linearized G_true at steady state (hss, p)
a      = p(1:4);
Atank  = p(5:8);
gamma1 = p(9);
gamma2 = p(10);
g      = p(11);

% Exact analytical tank time constants at steady state [s]
T_true = (Atank ./ a) .* sqrt(2 * hss / g);
T1_t = T_true(1); T2_t = T_true(2);
T3_t = T_true(3); T4_t = T_true(4);
A1   = Atank(1);  A2   = Atank(2);

s = tf('s');
G_true = [ (gamma1*T1_t/A1)/(1 + T1_t*s),                      ((1 - gamma2)*T1_t/A1)/((1 + T1_t*s)*(1 + T3_t*s));
           ((1 - gamma1)*T2_t/A2)/((1 + T2_t*s)*(1 + T4_t*s)), (gamma2*T2_t/A2)/(1 + T2_t*s) ];

%% 2. Simulate unit step responses on the same time grid
t_plot = (0:Ts:tend)';
[y_true, ~] = step(G_true, t_plot);   % N x 2 x 2 (time x output x input)
[y_id,   ~] = step(G,      t_plot);   % N x 2 x 2

%% 3. Plot 2x2 Step Response Comparison (Actual G vs. Identified G vs. Data)
figure('Color', 'w');
for i = 1:2          % Output h_i
    for j = 1:2      % Input F_j
        subplot(2, 2, (i-1)*2 + j);
        
        plot(t_plot/60, y_true(:, i, j), 'k-',  'LineWidth', 1.8); hold on;
        plot(t_plot/60, y_id(:, i, j),   'r--', 'LineWidth', 1.6);
        
        % Optional: overlay the normalized experimental data used for identification
        if j == 1
            plot(t_id/60, S1_id(:, i), 'b:', 'LineWidth', 1.0);
        else
            plot(t_id/60, S2_id(:, i), 'b:', 'LineWidth', 1.0);
        end
        
        grid on;
        xlabel('Time [min]');
        ylabel(sprintf('S_{%d%d} [cm / (cm^3/s)]', i, j));
        title(sprintf('Channel G_{%d%d}(s): F_%d \\rightarrow h_%d', i, j, j, i));
        legend('Actual Linear G_{true}', 'Identified G_{id}', 'Normalized Data', 'Location', 'best');
    end
end
sgtitle('Step Response Comparison: Actual Linearized G vs. Identified G');

%% 4. Quantify Accuracy (Parameter Error & Step Response)
theta_true = [gamma1; gamma2; T_true];
paramNames = {'gamma1'; 'gamma2'; 'T1'; 'T2'; 'T3'; 'T4'};
relErrorPct = 100 * (theta_hat - theta_true) ./ theta_true;

ParamComparison = table(paramNames, theta_true, theta_hat, relErrorPct, ...
    'VariableNames', {'Parameter', 'Actual', 'Identified', 'RelError_Pct'})

% NRMSE 
for i = 1:2
    for j = 1:2
        yt = y_true(:, i, j);
        yi = y_id(:, i, j);
        fitPct = 100 * (1 - norm(yt - yi) / norm(yt - mean(yt)));
        fprintf('G_%d%d Fit vs. Actual Linear G: %.2f%%\n', i, j, fitPct);
    end
end


%% Markov Parameters (Actual Linearized G_true vs. Identified G)

Tm = 1;       % Sampling time [s]
Nm = 300;     % Number of Markov matrices H_1,...,H_Nm

% 1. Discretize both models with ZOH and extract state-space matrices
[A_true, B_true, C_true, ~] = ssdata(c2d(G_true, Tm, 'zoh'));
[A_id,   B_id,   C_id,   ~] = ssdata(c2d(G,      Tm, 'zoh'));

ny = size(C_id, 1);
nu = size(B_id, 2);

Htrue  = zeros(Nm, ny, nu);
Hmodel = zeros(Nm, ny, nu);

% 2. Compute Markov parameters H_k in a loop
for k = 1:Nm
    Htrue(k, :, :)  = markov(C_true, A_true, B_true, k);
    Hmodel(k, :, :) = markov(C_id,   A_id,   B_id,   k);
end

% 3. Plot each input-output channel
k_vec = (1:Nm)';

figure('Color', 'w');
for i = 1:2
    for j = 1:2
        subplot(2, 2, (i-1)*2 + j);

        plot(k_vec, Htrue(:,i,j),  'k-',  'LineWidth', 1.5); hold on;
        plot(k_vec, Hmodel(:,i,j), 'r--', 'LineWidth', 1.5);

        grid on;
        xlabel('Sample index k');
        ylabel(sprintf('H_{%d%d}(k)', i, j));
        title(sprintf('Channel (%d,%d): F_%d \\rightarrow h_%d', i, j, j, i));
        legend('Actual Linear G_{true}', 'Identified G_{id}', 'Location', 'best');
    end
end

sgtitle(sprintf('Markov Parameters Comparison (T_m = %g s)', Tm));


%% Keep results

Gidentified = G;
save('FourTankSystem/data/identifiedModel.mat', 'Gidentified', 'us', 'p');

Hidentified = Hmodel;
Hactual     = Htrue;
save('FourTankSystem/data/markovProblem4.mat', 'Hidentified', 'Hactual', 'Tm', 'Nm', 'p', 'us');

sysIdentifiedDisc = c2d(Gidentified, Ts, 'zoh');
[Aid, Bid, Cyid, Did] = ssdata(sysIdentifiedDisc);
A1 = p(5);  A2 = p(6);  rhoFluid = p(12);

Ac_id = [-1/T1,  0,     1/T3,  0;
          0,    -1/T2,  0,     1/T4;
          0,     0,    -1/T3,  0;
          0,     0,     0,    -1/T4];

Bc_id = [g1,     0;
         0,      g2;
         0,      1 - g2;
         1 - g1, 0];

Ec_id = [0, 0;
         0, 0;
         1, 0;
         0, 1];

Cdisc = [1/(rhoFluid*A1), 0,               0, 0;
         0,               1/(rhoFluid*A2), 0, 0];

% Discretize [Bc_id, Ec_id] together with zero-order hold
[Adisc, BEdisc] = c2dzoh(Ac_id, [Bc_id, Ec_id], Ts);
Bdisc = BEdisc(:, 1:2);
Edisc = BEdisc(:, 3:4);

save('FourTankSystem/data/identifiedModelSS.mat', ...
     'Gidentified', 'theta_hat', ...
     'Adisc', 'Bdisc', 'Cdisc', 'Edisc', ...
     'xss', 'us', 'd', 'yss', 'Ts', 'p');
%% Save all generated figures to ../figs/Problem4
outDir = fullfile('FourTankSystem','figs', 'Problem4');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

% Descriptive filenames matching the exact order your script creates figures
figNames = { ...
    '01_step_F1_deterministic', ...
    '02_norm_step_F1_deterministic', ...
    '03_step_F2_deterministic', ...
    '04_norm_step_F2_deterministic', ...
    '05_step_F1_low_noise', ...
    '06_norm_step_F1_low_noise', ...
    '07_step_F1_med_noise', ...
    '08_norm_step_F1_med_noise', ...
    '09_step_F1_high_noise', ...
    '10_norm_step_F1_high_noise', ...
    '11_step_F2_low_noise', ...
    '12_norm_step_F2_low_noise', ...
    '13_step_F2_med_noise', ...
    '14_norm_step_F2_med_noise', ...
    '15_step_F2_high_noise', ...
    '16_norm_step_F2_high_noise', ...
    '17_step_comparison_Gtrue_vs_Gid', ...
    '18_markov_parameters' ...
};

figs = findall(0, 'Type', 'figure');
% Sort figures by their Figure Number (1 to 18)
[~, idx] = sort([figs.Number]);
figs = figs(idx);

for k = 1:length(figs)
    if k <= length(figNames)
        fname = figNames{k};
    else
        fname = sprintf('figure_%02d', k);
    end
    
    % Save as high-res PNG (use '.pdf' instead if writing a LaTeX report)
    exportgraphics(figs(k), fullfile(outDir, [fname '.png']), 'Resolution', 300);
end
fprintf('Saved %d figures to %s\n', length(figs), outDir);

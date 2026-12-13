%% Nonlinear PEM (10 Parameters: a1..a4, A1..A4, gamma1..gamma2)
clc;
clear;
close all;
set(0, 'DefaultFigureWindowState', 'maximized');

%% 1. Parameters & Steady-State Operating Point
p = FourTankStandardParams();
[us, d] = FourTankOperatingInputs();

xs0 = [12000; 9000; 5000; 2500];
xss = fsolve(@ModifiedFourTankSystemWrap, xs0, [], us, p, d);

%% Simulation & PRBS Input Generation (Identification Dataset)
Ts     = 1;                % Sampling time [s]
T_hold = 40;               % Minimum hold time between switches [s]
N      = 90 * T_hold;     
t      = (0:N-1)' * Ts;

rng(1);
Band     = [0, 1/T_hold];
prbs_raw = idinput([N, 2], 'prbs', Band, [-1, 1]);

amp1 = 0.30 * us(1);
amp2 = 0.30 * us(2);

uPhys = [us(1) + amp1 * prbs_raw(:, 1)';
         us(2) + amp2 * prbs_raw(:, 2)'];  

%% 3. Stochastic Nonlinear Plant Simulation
sigma_F3   = 2.0;          % Continuous-time disturbance diffusion [cm^3/s / sqrt(s)]
sigma_F4   = 2.0;
sigma_meas = 0.1;          % Measurement noise std [cm]

Qd = diag([sigma_F3^2, sigma_F4^2]) * Ts;
R  = sigma_meas^2 * eye(2);

dPhys = d + chol(Qd, 'lower') * randn(2, N);

xTrue = zeros(4, N);
yMeas = zeros(2, N);
xTrue(:, 1) = xss;
yMeas(:, 1) = FourTankSystemSensorNoise(xTrue(:, 1), p, R);

for k = 1:N-1
    [~, Xk] = ode15s(@(time, state) ModifiedFourTankSystem(time, state, uPhys(:, k), p, dPhys(:, k)), ...
                     [t(k) t(k+1)], xTrue(:, k));
    xTrue(:, k+1) = Xk(end, :)';
    yMeas(:, k+1) = FourTankSystemSensorNoise(xTrue(:, k+1), p, R);
end

%% 4. Pack CD-EKF Parameters & Run Nonlinear PEM Optimization
rho        = p(12);
Atank      = p(5:8);
sigmaH0    = 0.5;
sigmaMass0 = rho * Atank * sigmaH0;
sigmaFlow0 = [1; 1];

cdekfParams.R       = R;
cdekfParams.P0      = diag([sigmaMass0.^2; sigmaFlow0.^2]);
cdekfParams.x0_est  = [xss; d];
cdekfParams.sigma_a = [ zeros(4, 2);
                        sigma_F3, 0;
                        0,        sigma_F4 ];

% Non-augmented 4-state model 

modelNonAug.f = @(x, u, par) f(x, u, d, par);
modelNonAug.A = @A;   
modelNonAug.g = @g;
modelNonAug.C = @C;

cdekfNonAug.R       = R;
cdekfNonAug.P0      = diag(sigmaMass0.^2);
cdekfNonAug.x0_est  = xss;
cdekfNonAug.sigma_a = [ 0,            0;
                        0,            0;
                        rho*sigma_F3, 0;
                        0,            rho*sigma_F4 ];


%Augmented 6-state model
modelAug.f = @f_a;
modelAug.A = @A_a;
modelAug.g = @g_a;
modelAug.C = @C_a;



% theta = [a1; a2; a3; a4; A1; A2; A3; A4; gamma1; gamma2]
thetaTrue = p(1:10);
perturb   = [1.10; 0.90; 1.10; 0.90; 0.92; 1.08; 0.95; 1.05; 0.90; 1.10];
theta0    = thetaTrue .* perturb;

lb = [0.1*ones(4,1);  100*ones(4,1); 0.05; 0.05];
ub = [5.0*ones(4,1); 1000*ones(4,1); 0.95; 0.95];

objFun = @(theta) V_ML_CDEKF(theta, t, uPhys, yMeas, p, cdekfNonAug, modelNonAug);
% objFun = @(theta) V_ML_CDEKF(theta, t, uPhys, yMeas, p, cdekfParams, modelAug)

options = optimoptions('fmincon', ...
    'Display', 'iter', ...
    'Algorithm', 'interior-point', ...
    'FiniteDifferenceStepSize', 1e-4, ...
    'OptimalityTolerance', 1e-5, ...
    'StepTolerance', 1e-5);

[thetaHat, Vmin] = fmincon(objFun, theta0, [], [], [], [], lb, ub, [], options);

% Parameter Comparison Table
paramNames = {'a1'; 'a2'; 'a3'; 'a4'; 'A1'; 'A2'; 'A3'; 'A4'; 'gamma1'; 'gamma2'};
relErrPct  = 100 * (thetaHat - thetaTrue) ./ thetaTrue;
ParamTable = table(paramNames, thetaTrue, thetaHat, relErrPct)

%% 5. Run CD-EKF on Identification Experiment & Validation Experiment
pHat       = p;
pHat(1:10) = thetaHat;

% Run CD-EKF with True vs. Identified parameters on the exact same measurement vector yMeas
[hTrue_id,  xHat_true_id] = runCDEKFOnData(t, uPhys, yMeas, p,    cdekfParams);
[hHat_id,   xHat_hat_id]  = runCDEKFOnData(t, uPhys, yMeas, pHat, cdekfParams);

% Generate Validation PRBS 
rng(99);
prbs_val = idinput([N, 2], 'prbs', Band, [-1, 1]);
uVal = [us(1) + amp1 * prbs_val(:, 1)';
        us(2) + amp2 * prbs_val(:, 2)'];
dVal = d + chol(Qd, 'lower') * randn(2, N);

% Simulate State Estimation
xVal = zeros(4, N);
yVal = zeros(2, N);
xVal(:, 1) = xss;
yVal(:, 1) = FourTankSystemSensorNoise(xVal(:, 1), p, R);
for k = 1:N-1
    [~, Xk] = ode15s(@(time, state) ModifiedFourTankSystem(time, state, uVal(:, k), p, dVal(:, k)), ...
                     [t(k) t(k+1)], xVal(:, k));
    xVal(:, k+1) = Xk(end, :)';
    yVal(:, k+1) = FourTankSystemSensorNoise(xVal(:, k+1), p, R);
end
hValTrue = xVal ./ (rho * p(5:8));

[hTrue_val, ~] = runCDEKFOnData(t, uVal, yVal, p,    cdekfParams);
[hHat_val,  ~] = runCDEKFOnData(t, uVal, yVal, pHat, cdekfParams);

% Compute Goodness of Fit 
ny = 2;
GOF_true_id  = (100 / ny) * sum(arrayfun(@(i) 1 - norm(yMeas(i,:) - hTrue_id(i,:)) / norm(yMeas(i,:) - mean(yMeas(i,:))), 1:ny));
GOF_hat_id   = (100 / ny) * sum(arrayfun(@(i) 1 - norm(yMeas(i,:) - hHat_id(i,:))  / norm(yMeas(i,:) - mean(yMeas(i,:))), 1:ny));

GOF_true_val = (100 / ny) * sum(arrayfun(@(i) 1 - norm(yVal(i,:)  - hTrue_val(i,:)) / norm(yVal(i,:) - mean(yVal(i,:))), 1:ny));
GOF_hat_val  = (100 / ny) * sum(arrayfun(@(i) 1 - norm(yVal(i,:)  - hHat_val(i,:))  / norm(yVal(i,:) - mean(yVal(i,:))), 1:ny));

fprintf('\n--- Goodness of Fit (GOF) ---\n');
fprintf('Identification Data | True Model: %.2f%% | Identified Model: %.2f%%\n', GOF_true_id, GOF_hat_id);
fprintf('Validation Data     | True Model: %.2f%% | Identified Model: %.2f%%\n', GOF_true_val, GOF_hat_val);

%% 7. Plot Identification Experiment & CD-EKF Estimates
hTrue_plant = xTrue ./ (rho * p(5:8));

figure('Color', 'w');
for i = 1:4
    subplot(2, 2, i);
    if i <= 2
        plot(t/60, yMeas(i,:), 'Color', [0.75 0.75 0.75], 'LineWidth', 0.8); hold on;
    end
    plot(t/60, hTrue_plant(i,:), 'k-',  'LineWidth', 1.4); hold on;
    plot(t/60, hTrue_id(i,:),    'b--', 'LineWidth', 1.2);
    plot(t/60, hHat_id(i,:),     'r-.', 'LineWidth', 1.3);
    xlabel('Time [min]');
    ylabel(sprintf('h_%d [cm]', i));
    title(sprintf('Tank %d Level', i));
    if i <= 2
        legend('Measured y_k', 'True Level', 'CD-EKF (True Params)', 'CD-EKF (Identified Params)', 'Location', 'best');
    else
        legend('True Level', 'CD-EKF (True Params)', 'CD-EKF (Identified Params)', 'Location', 'best');
    end
    grid on;
end
sgtitle('Identification Experiment & CD-EKF State Estimates');

figure('Color', 'w');
for i = 1:2
    subplot(2, 1, i);
    plot(t/60, uPhys(i,:), 'k-', 'LineWidth', 1.2);
    xlabel('Time [min]');
    ylabel(sprintf('F_%d [cm^3/s]', i));
    title(sprintf('PRBS Manipulated Input F_%d', i));
    grid on;
end
sgtitle('PRBS Excitation Inputs');



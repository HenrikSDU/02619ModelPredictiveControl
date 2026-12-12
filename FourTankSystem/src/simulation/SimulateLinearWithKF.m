function simOut = SimulateLinearWithKF(t, x0, U, p, linModel, kfParams)
% SimulateLinearWithKF Simulates a discrete-time linear state-space system
% (in deviation variables) alongside stationary and dynamic Kalman filters.
%
% Inputs:
%   t        - Time vector [1 x N]
%   x0       - Initial state deviation vector [nx x 1] (dx0 = x0_phys - xss)
%   U        - Control input deviation trajectory [nu x N] (dU = u_phys - us)
%   p        - System parameters vector (used to convert masses to tank levels)
%   linModel - Struct with fields: .A, .B, .G, .C, .xss
%   kfParams - Struct with fields: .Q, .R, .P0, .KfxStatic, .x0_est (optional)
%
% Output:
%   simOut   - Struct containing deviation trajectories, physical states,
%              tank levels, measurements, and KF estimates

    N  = numel(t);
    nx = size(linModel.A, 1);
    ny = size(linModel.C, 1);
    nw = size(linModel.G, 2);

    % Extract tank cross-sectional areas and density for level conversion
    Atank = p(5:8);
    rho   = p(12);

    % Compute lower Cholesky factors for noise generation
    LQ = chol(kfParams.Q, 'lower');
    LR = chol(kfParams.R, 'lower');

    % Preallocate trajectories (in deviation coordinates)
    X                = zeros(nx, N);
    Y                = zeros(ny, N);
    XfilteredStatic  = zeros(nx, N);
    XfilteredDynamic = zeros(nx, N);
    GainDynamic      = zeros(nx, ny, N);

    X(:,1) = x0;

    % Initialize filter predictions (in deviation coordinates)
    if isfield(kfParams, 'x0_est') && ~isempty(kfParams.x0_est)
        xPredictedStatic  = kfParams.x0_est;
        xPredictedDynamic = kfParams.x0_est;
    else
        xPredictedStatic  = zeros(nx, 1);
        xPredictedDynamic = zeros(nx, 1);
    end
    PpredictedDynamic = kfParams.P0;

    for k = 1:N

        % Simulated measurement: shared by both filters
        vk     = LR * randn(ny, 1);
        Y(:,k) = linModel.C * X(:,k) + vk;

        % 1. Measurement Update (Correction at step k)
        [XfilteredStatic(:,k), ~] = ...
            KalmanUpdateStatic(xPredictedStatic, Y(:,k), linModel.C, kfParams.KfxStatic);

        [XfilteredDynamic(:,k), PfilteredDynamic, ~, ~ , Kk] = ...
            KalmanUpdateDynamic(xPredictedDynamic, PpredictedDynamic, Y(:,k), linModel.C, kfParams.R);

        GainDynamic(:,:,k) = Kk;

        % 2. Time Update (Prediction from step k to k+1)
        if k < N
            % Simulated plant: same trajectory for both filters
            wk       = LQ * randn(nw, 1);
            X(:,k+1) = linModel.A * X(:,k) + linModel.B * U(:,k) + linModel.G * wk;

            % Stationary filter prediction
            xPredictedStatic = ...
                KalmanPredictStatic(XfilteredStatic(:,k), U(:,k), linModel.A, linModel.B);

            % Dynamic filter prediction
            [xPredictedDynamic, PpredictedDynamic] = ...
                KalmanPredictDynamic(XfilteredDynamic(:,k), PfilteredDynamic, U(:,k), ...
                                     linModel.A, linModel.B, linModel.G, kfParams.Q);
        end
    end

    % Convert mass state deviations (first 4 states) into absolute tank levels [cm]
    HallTrue    = (linModel.xss(1:4) + X(1:4,:))                ./ (rho * Atank);
    HallStatic  = (linModel.xss(1:4) + XfilteredStatic(1:4,:))  ./ (rho * Atank);
    HallDynamic = (linModel.xss(1:4) + XfilteredDynamic(1:4,:)) ./ (rho * Atank);

    % Pack results into output struct
    simOut.t                = t;
    simOut.X                = X;
    simOut.Y                = Y;
    simOut.XfilteredStatic  = XfilteredStatic;
    simOut.XfilteredDynamic = XfilteredDynamic;
    simOut.GainDynamic      = GainDynamic;
    simOut.HallTrue         = HallTrue;
    simOut.HallStatic       = HallStatic;
    simOut.HallDynamic      = HallDynamic;
end

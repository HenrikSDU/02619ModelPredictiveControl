function simOut = SimulateNonlinearWithLinearKF(t, x0, u, d, p, linModel, kfParams)
% SimulateNonlinearWithLinearKF Simulates the nonlinear Four-Tank system
% alongside stationary and dynamic linear Kalman filters.
%
% Inputs:
%   t        - Time vector [1 x N]
%   x0       - Initial physical state vector [nx_plant x 1]
%   u        - Control input trajectory [nu x N]
%   d        - Disturbance trajectory [nd x N]
%   p        - System parameters vector
%   linModel - Struct with fields: .A, .B, .G, .C, .xss, .us, .yss
%   kfParams - Struct with fields: .Q, .R, .P0, .KfxStatic, .x0_est (optional)
%
% Output:
%   simOut   - Struct containing plant states, measurements, and KF estimates

    N        = numel(t);
    nxPlant  = numel(x0);
    nxFilter = size(linModel.A, 1);
    nh       = 4;
    ny       = size(linModel.C, 1);
    nz       = 2;

    % Preallocate nonlinear plant trajectories
    x      = zeros(nxPlant, N);
    h      = zeros(nh, N);
    y      = zeros(ny, N);
    yClean = zeros(ny, N);
    z      = zeros(nz, N);

    x(:,1) = x0;

    % Preallocate linear KF estimates (stored in physical coordinates)
    XfilteredStatic  = zeros(nxFilter, N);
    XfilteredDynamic = zeros(nxFilter, N);
    GainDynamic      = zeros(nxFilter, ny, N);

    % Initialize filter predictions in DEVIATION variables
    if isfield(kfParams, 'x0_est') && ~isempty(kfParams.x0_est)
        xInitEst = kfParams.x0_est;
    else
        xInitEst = linModel.xss; % Default to steady-state operating point
    end

    dxPredictedStatic  = xInitEst - linModel.xss;
    dxPredictedDynamic = xInitEst - linModel.xss;
    PpredictedDynamic  = kfParams.P0;

    % Store continuous-time trajectory
    T = [];
    X = [];

    for k = 1:N

        % 1. Nonlinear plant outputs and noisy measurement at step k
        h(:,k)      = FourTankSystemLevels(x(:,k), p);
        yClean(:,k) = FourTankSystemSensor(x(:,k), p);
        y(:,k)      = FourTankSystemSensorNoise(x(:,k), p, kfParams.R);
        z(:,k)      = FourTankSystemOutput(x(:,k), p);

        % Convert measurement to deviation variable
        dyk = y(:,k) - linModel.yss;

        % 2. Kalman Filter Measurement Update (at step k)
        [dxFilteredStatic, ~] = ...
            KalmanUpdateStatic(dxPredictedStatic, dyk, linModel.C, kfParams.KfxStatic);

        [dxFilteredDynamic, PfilteredDynamic, ~, ~, Kk] = ...
            KalmanUpdateDynamic(dxPredictedDynamic, PpredictedDynamic, dyk, linModel.C, kfParams.R);

        % Store estimates in physical coordinates
        XfilteredStatic(:,k)  = linModel.xss + dxFilteredStatic;
        XfilteredDynamic(:,k) = linModel.xss + dxFilteredDynamic;
        GainDynamic(:,:,k)    = Kk;

        % 3. Advance nonlinear plant and KF predictions to step k+1
        if k < N
            uk = u(:,k);
            dk = d(:,k);

            [Tk, Xk] = ode15s(@(time, state) ModifiedFourTankSystem(time, state, uk, p, dk), ...
                              [t(k) t(k+1)], x(:,k));

            x(:,k+1) = Xk(end,:)';
            T = [T; Tk];
            X = [X; Xk];

            % Convert control input to deviation variable
            duk = uk - linModel.us;

            % Time update (prediction) for linear KFs
            dxPredictedStatic = ...
                KalmanPredictStatic(dxFilteredStatic, duk, linModel.A, linModel.B);

            [dxPredictedDynamic, PpredictedDynamic] = ...
                KalmanPredictDynamic(dxFilteredDynamic, PfilteredDynamic, duk, ...
                                     linModel.A, linModel.B, linModel.G, kfParams.Q);
        end
    end

    % Pack results into output struct
    simOut.t                = t;
    simOut.x                = x;
    simOut.h                = h;
    simOut.y                = y;
    simOut.yClean           = yClean;
    simOut.z                = z;
    simOut.T                = T;
    simOut.X                = X;
    simOut.XfilteredStatic  = XfilteredStatic;
    simOut.XfilteredDynamic = XfilteredDynamic;
    simOut.GainDynamic      = GainDynamic;
end

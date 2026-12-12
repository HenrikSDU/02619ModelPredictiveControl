function simOut = SimulateNonlinearWithCDEKF(t, x0, u, d, p, cdekfParams)
% Simulates the nonlinear Four-Tank system alongside the 6-state Augmented CD-EKF.
%
% Inputs:
%   t           - Time vector [N x 1] or [1 x N]
%   x0          - Initial physical tank masses [4 x 1]
%   u           - Control input trajectory [2 x N]
%   d           - Disturbance trajectory [2 x N]
%   p           - System parameters vector
%   cdekfParams - Struct with fields: .R, .P0, .x0_est (6x1), .sigma_a (6x2)

    N       = numel(t);
    nxPlant = numel(x0);
    nxa     = numel(cdekfParams.x0_est); % 6 augmented states [x; d]
    ny      = size(cdekfParams.R, 1);

    % Preallocate plant trajectories
    x      = zeros(nxPlant, N);
    h      = zeros(4, N);
    y      = zeros(ny, N);
    yClean = zeros(ny, N);
    z      = zeros(2, N);
    x(:,1) = x0;

    % Preallocate CD-EKF estimates (in physical coordinates)
    XaFiltered = zeros(nxa, N);
    PaFiltered = zeros(nxa, nxa, N);

    % Initialize CD-EKF prediction
    xPredicted = cdekfParams.x0_est;
    Ppredicted = cdekfParams.P0;

    % Diffusion matrix handle (6x2 with zeros on tank states)
    Ga_handle = @(xa, uk, theta) cdekfParams.sigma_a;

    for k = 1:N
        % 1. Nonlinear plant outputs and noisy measurement at step k
        h(:,k)      = FourTankSystemLevels(x(:,k), p);
        yClean(:,k) = FourTankSystemSensor(x(:,k), p);
        y(:,k)      = FourTankSystemSensorNoise(x(:,k), p, cdekfParams.R);
        z(:,k)      = FourTankSystemOutput(x(:,k), p);

        % 2. CD-EKF Measurement Update (at step k)
        [XaFiltered(:,k), PaFiltered(:,:,k)] = ...
            CDEKFUpdate(@g_a, @C_a, xPredicted, Ppredicted, y(:,k), cdekfParams.R, p);

        % 3. Advance nonlinear plant and CD-EKF prediction to step k+1
        if k < N
            uk = u(:,k);
            dk = d(:,k);
            dt = t(k+1) - t(k);

            [~, Xk] = ode15s(@(time, state) ModifiedFourTankSystem(time, state, uk, p, dk), ...
                             [t(k) t(k+1)], x(:,k));
            x(:,k+1) = Xk(end,:)';

            % Time update (prediction) from t(k) to t(k+1)
            [xPredicted, Ppredicted] = ...
                CDEKFPredict(@f_a, @A_a, Ga_handle, t(k), dt, ...
                             XaFiltered(:,k), PaFiltered(:,:,k), uk, p);
        end
    end

    % Convert mass estimates (states 1:4) to tank levels [cm]
    rho   = p(12);
    Atank = p(5:8);

    simOut.t          = t;
    simOut.x          = x;
    simOut.h          = h;
    simOut.y          = y;
    simOut.yClean     = yClean;
    simOut.z          = z;
    simOut.XaFiltered = XaFiltered;
    simOut.PaFiltered = PaFiltered;
    simOut.HallCDEKF  = XaFiltered(1:4,:) ./ (rho * Atank);
    simOut.Dcdekf     = XaFiltered(5:6,:);
end

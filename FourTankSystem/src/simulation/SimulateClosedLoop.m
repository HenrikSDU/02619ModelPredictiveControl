function simOut = SimulateClosedLoop(t, x0, p, plantType, kfType, distType, mpc, mpcType, cfg)
% Generic closed-loop Four-Tank simulator.
%
% Inputs:
%   t         - Time vector [N x 1] or [1 x N]
%   x0        - Initial physical tank masses [4 x 1]
%   p         - Parameter vector from FourTankStandardParams()
%   plantType : 'nonlinear' | 'linear'
%   kfType    : 'cdekf' | 'kfStatic' | 'kfDynamic' | 'true'
%   distType  : 'fixed' | 'piecewise' | 'langevin' | 'langevinstatedependent'
%   mpc       - Designed MPC struct (with field .N)
%   mpcType   : 'unconstrained' | 'input' | 'soft' | 'softEconomic' | 'nmpc'
%   cfg       - Struct with operating point and scenario fields:
%                 .xss, .us, .ds, .yss, .zss
%                 .Adisc, .Bdisc, .Cdisc, .Gdisc, .Edisc (as needed)
%                 .R, .seed (optional, default 1)
%                 .kf, .r, .ubar, .cProfile, .useEstimatedDist

    N       = numel(t);
    nxPlant = numel(x0);
    nu      = numel(cfg.us);
    ny      = numel(cfg.yss);
    nz      = numel(cfg.zss);
    Npred   = mpc.N;

    ds = cfg.ds(:);
    if ~isfield(cfg, 'ubar') || isempty(cfg.ubar)
        cfg.ubar = zeros(nu, 1);
    end
    if ~isfield(cfg, 'useEstimatedDist')
        cfg.useEstimatedDist = any(strcmpi(kfType, {'cdekf', 'augkf'}));
    end
    if isfield(cfg, 'seed') && ~isempty(cfg.seed)
        seed = cfg.seed;
    else
        seed = 1;
    end

    % Generate disturbances
    Ts = t(2) - t(1);
    d  = GenerateDisturbances(t, Ts, distType, seed);

    if isfield(cfg, 'dStep') && ~isempty(cfg.dStep)
        d = d + cfg.dStep;
    end

    % Lower Cholesky factor for measurement noise vk = LR * randn(ny, 1)
    LR = chol(cfg.R, 'lower');

    % Preallocate logs (stored in physical coordinates)
    x       = zeros(nxPlant, N);
    h       = zeros(4, N);
    yClean  = zeros(ny, N);
    vMeas   = zeros(ny, N);
    y       = zeros(ny, N);
    z       = zeros(nz, N);
    u       = zeros(nu, N-1);
    slack   = zeros(nz, N-1);
    xHatLog = zeros(nxPlant, N);
    dHatLog = zeros(2, N);
    zRefLog = zeros(nz, N);
    uPlanLog = nan(nu, Npred, N-1);
    zPlanLog = nan(nz, Npred, N-1);


    x(:, 1) = x0(:);

    % Initialize estimator
    kfState      = KFInit(kfType, x0, ds, cfg);
    uPrevDev     = zeros(nu, 1);
    previousPlan = [];

    rho   = p(12);
    Atank = p(5:8);

    for k = 1:N
        % Get feedback and add measurement noise directly
        [h(:, k), yClean(:, k), z(:, k)] = GetFeedback( ...
            plantType, x(:, k), p, cfg, rho, Atank);
        vMeas(:, k) = LR * randn(ny, 1);
        y(:, k)     = yClean(:, k) + vMeas(:, k);

        % Estimator measurement update at step k
        ukLastPhys = cfg.us + uPrevDev;
        [kfState, xHat, dHat] = KFUpdate( ...
            kfType, kfState, y(:, k), ukLastPhys, x(:, k), d(:, k), p, cfg);
        xHatLog(:, k) = xHat;
        dHatLog(:, k) = dHat;
        
        rkStep = SliceHorizon(cfg.r, k, 1, nz);
        if any(strcmpi(mpcType, {'nmpc', 'pid'}))
            zRefLog(:, k) = rkStep;
        else
            zRefLog(:, k) = cfg.zss + rkStep;
        end
        if k < N
             rk = SliceHorizon(cfg.r, k, Npred, nz);

            [ukDev, UkPlan, Ek, ZkPlan] = SolveMPC( ...
                                     mpc, mpcType, xHat, rk, uPrevDev, previousPlan, dHat, k, Npred, nz, cfg);

            if ~strcmpi(mpcType, 'pid')
                if any(strcmpi(mpcType, {'nmpc', 'nonlineareconomic'}))
                    uPlanLog(:, :, k) = reshape(UkPlan, nu, Npred);
                else
                    uPlanLog(:, :, k) = cfg.us + reshape(UkPlan, nu, Npred);
                end
                zPlanLog(:, :, k) = ZkPlan;
            end

            ukPhys  = cfg.us + ukDev;
            u(:, k) = ukPhys;
            if ~isempty(Ek)
                slack(:, k) = Ek(1:nz);
            end

            % Simulate plant from t(k) to t(k+1)
            dt = t(k+1) - t(k);
            x(:, k+1) = SimPlant(plantType, x(:, k), ukPhys, d(:, k), t(k), dt, p, cfg, ds);

            % State propagation from t(k) to t(k+1)
            kfState = KFPredict(kfType, kfState, t(k), dt, ukPhys, p, cfg);

            uPrevDev     = ukDev;
            previousPlan = UkPlan;
        end
    end

    simOut.t = t;
    simOut.x = x;
    simOut.h = h;
    simOut.yClean = yClean;
    simOut.y = y;
    simOut.vMeas = vMeas;
    simOut.z = z;
    simOut.u = u;
    simOut.d = d;
    simOut.slack = slack;
    simOut.xHat = xHatLog;
    simOut.dHat = dHatLog;
    simOut.zRef = zRefLog;
    simOut.hHat = xHatLog(1:4, :) ./ (rho * Atank);
    simOut.plantType = plantType;
    simOut.kfType = kfType;
    simOut.distType = distType;
    simOut.mpcType = mpcType;
    simOut.uPlan = uPlanLog;
    simOut.zPlan = zPlanLog;

end

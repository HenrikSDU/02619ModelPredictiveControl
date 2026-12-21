function [ukDev, UkPlan, Ek] = SolveMPC(mpc, mpcType, xHat, rk, uPrevDev, previousPlan, dHat, k, Npred, nz, cfg)
    Ek   = [];
    xDev = xHat - cfg.xss;
    dDev = dHat - cfg.ds(:);

    if size(cfg.r, 2) == 1
        Rmat = repmat(cfg.r(:), 1, Npred);
    else
        idx  = min((k+1):(k+Npred), size(cfg.r, 2));
        Rmat = cfg.r(:, idx);
    end
    Rstack = Rmat(:);

    switch lower(mpcType)
        case 'unconstrained'
            [ukDev, UkPlan, ~] = ComputeUnconstrainedMPC( ...
                mpc, xDev, Rstack, cfg.ubar, uPrevDev);

        case 'input'
            [ukDev, UkPlan, ~] = ComputeInputConstrainedMPC( ...
                mpc, xDev, Rstack, cfg.ubar, uPrevDev, previousPlan);

        case 'soft'
            [ukDev, UkPlan, ~, Ek] = ComputeInputSoftConstrainedMPC( ...
                mpc, xDev, Rstack, cfg.ubar, uPrevDev, previousPlan);

        case 'softeconomic'
            cHorizon = reshape(cfg.cProfile(:, k:k+Npred-1), [], 1);
            if cfg.useEstimatedDist && mpc.nd > 0
                dArg = dDev;
            else
                dArg = [];
            end
            [ukDev, UkPlan, ~, Ek] = ComputeSoftEconomicMPC( ...
                mpc, xDev, Rstack, cHorizon, uPrevDev, dArg);

        case 'nmpc'
            uPrevPhys = cfg.us + uPrevDev;

            if isempty(previousPlan)
                Uinit = repmat(uPrevPhys, 1, Npred);
            else
                Uinit = [previousPlan(:, 2:end), previousPlan(:, end)];
            end

            [ukPhys, UkPlan, ~, ~] = ComputeNMPCMultipleShooting( ...
                mpc, xHat, dHat, Rmat, uPrevPhys, Uinit);
            ukDev = ukPhys(:) - cfg.us;
        
        case 'pid'
            yPhys = cfg.zss + cfg.Cz * xDev;
            rPhys = cfg.r(:, min(k, size(cfg.r, 2)));

            if isempty(previousPlan)
                iState = zeros(nz, 1);
                yPrev  = yPhys;
            else
                iState = previousPlan(:, 1);
                yPrev  = previousPlan(:, 2);
            end

            [ukPhys, iState, yPrev] = PIDControl( ...
                iState, yPrev, rPhys, yPhys, cfg.us, ...
                mpc.Kp, mpc.Ti, mpc.Td, mpc.Ts, ...
                mpc.umin, mpc.umax, mpc.controllerType);

            UkPlan = [iState, yPrev];
            ukDev  = ukPhys(:) - cfg.us;

        otherwise
            error('Unknown mpcType: %s', mpcType);
    end
end

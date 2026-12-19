function [ukDev, UkPlan, Ek] = SolveMPC(mpc, mpcType, xHat, rk, uPrevDev, previousPlan, dHat, k, Npred, nz, cfg)
    Ek   = [];
    xDev = xHat - cfg.xss;
    dDev = dHat - cfg.ds(:);

    switch lower(mpcType)
        case 'unconstrained'
            [ukDev, UkPlan, ~] = ComputeUnconstrainedMPC( ...
                mpc, xDev, rk(1:nz), cfg.ubar, uPrevDev);

        case 'input'
            [ukDev, UkPlan, ~] = ComputeInputConstrainedMPC( ...
                mpc, xDev, rk(1:nz), cfg.ubar, uPrevDev, previousPlan);

        case 'soft'
            [ukDev, UkPlan, ~, Ek] = ComputeInputSoftConstrainedMPC( ...
                mpc, xDev, rk(1:nz), cfg.ubar, uPrevDev, previousPlan);

        case 'softeconomic'
            cHorizon = reshape(cfg.cProfile(:, k:k+Npred-1), [], 1);
            if cfg.useEstimatedDist && mpc.nd > 0
                dArg = dDev;
            else
                dArg = [];
            end
            [ukDev, UkPlan, ~, Ek] = ComputeSoftEconomicMPC( ...
                mpc, xDev, rk, cHorizon, uPrevDev, dArg);

        case 'nmpc'
            uPrevPhys = cfg.us + uPrevDev;

            if size(cfg.r, 2) == 1
                Rref = repmat(cfg.r(:), 1, Npred);
            else
                idx  = min(k:(k+Npred-1), size(cfg.r, 2));
                Rref = cfg.r(:, idx);
            end

            if isempty(previousPlan)
                Uinit = repmat(uPrevPhys, 1, Npred);
            else
                Uinit = [previousPlan(:, 2:end), previousPlan(:, end)];
            end

            [ukPhys, UkPlan, ~, ~] = ComputeNMPCMultipleShooting( ...
                mpc, xHat, dHat, Rref, uPrevPhys, Uinit);
            ukDev = ukPhys(:) - cfg.us;

        otherwise
            error('Unknown mpcType: %s', mpcType);
    end
end

function [ukDev, UkPlan, Ek, ZkPlan] = SolveMPC(mpc, mpcType, xHat, rk, uPrevDev, previousPlan, dHat, k, Npred, nz, cfg)
    Ek     = [];
    ZkPlan = nan(nz, Npred);
    xDev   = xHat - cfg.xss;
    dDev   = dHat - cfg.ds(:);

    if size(cfg.r, 2) == 1
        Rmat = repmat(cfg.r(:), 1, Npred);
    else
        idx  = min((k+1):(k+Npred), size(cfg.r, 2));
        Rmat = cfg.r(:, idx);
    end
    Rstack = Rmat(:);

    switch lower(mpcType)
        case 'unconstrained'
            [xMpc, wArg] = PrepareLMPCInputs(mpc, xDev, dDev, cfg);
            [ukDev, UkPlan, Zk] = ComputeUnconstrainedMPC( ...
                mpc, xMpc, Rstack, cfg.ubar, uPrevDev, wArg);
            ZkPlan = cfg.zss + reshape(Zk, nz, Npred);

        case 'input'
            [xMpc, wArg] = PrepareLMPCInputs(mpc, xDev, dDev, cfg);
            [ukDev, UkPlan, Zk] = ComputeInputConstrainedMPC( ...
                mpc, xMpc, Rstack, cfg.ubar, uPrevDev, previousPlan, wArg);
            ZkPlan = cfg.zss + reshape(Zk, nz, Npred);

        case 'soft'
            [xMpc, wArg] = PrepareLMPCInputs(mpc, xDev, dDev, cfg);
            [ukDev, UkPlan, Zk, Ek] = ComputeInputSoftConstrainedMPC( ...
                mpc, xMpc, Rstack, cfg.ubar, uPrevDev, previousPlan, wArg);
            ZkPlan = cfg.zss + reshape(Zk, nz, Npred);

        case 'softeconomic'
            cHorizon = reshape(cfg.cProfile(:, k:k+Npred-1), [], 1);
            if cfg.useEstimatedDist && mpc.nd > 0
                dArg = dDev;
            else
                dArg = [];
            end
            [ukDev, UkPlan, Zk, Ek] = ComputeSoftEconomicMPC( ...
                mpc, xDev, Rstack, cHorizon, uPrevDev, dArg);
            ZkPlan = cfg.zss + reshape(Zk, nz, Npred);

        case 'nonlineareconomic'
            uPrevPhys = cfg.us + uPrevDev;
            if isempty(previousPlan)
                Uinit = repmat(uPrevPhys, 1, Npred);
            else
                Uinit = [previousPlan(:, 2:end), previousPlan(:, end)];
            end
            [ukPhys, UkPlan, Zk, Ek] = ComputeNonlinearEconomicMPC( ...
                mpc, xHat, dHat, cfg.zss + Rmat, ...
                cfg.cProfile(:, k:k+Npred-1), uPrevPhys, Uinit);
            ukDev  = ukPhys(:) - cfg.us;
            Ek     = Ek(:);
            ZkPlan = Zk;   % already physical [nz x Npred]

        case 'nmpc'
            uPrevPhys = cfg.us + uPrevDev;
            if isempty(previousPlan)
                Uinit = repmat(uPrevPhys, 1, Npred);
            else
                Uinit = [previousPlan(:, 2:end), previousPlan(:, end)];
            end
            [ukPhys, UkPlan, Zk, ~] = ComputeNMPCMultipleShooting( ...
                mpc, xHat, dHat, Rmat, uPrevPhys, Uinit);
            ukDev  = ukPhys(:) - cfg.us;
            ZkPlan = Zk;   % already physical [nz x Npred]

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

function [xMpc, wArg] = PrepareLMPCInputs(mpc, xDev, dDev, cfg)
    useDist = isfield(cfg, 'useEstimatedDist') && cfg.useEstimatedDist;
    nxMpc   = size(mpc.Phi_x, 2);

    if nxMpc == numel(xDev) + numel(dDev)
        % 6-state augmented LMPC: dDev is part of the state vector
        if useDist
            xMpc = [xDev; dDev];
        else
            xMpc = [xDev; zeros(size(dDev))];
        end
        wArg = [];
    else
        % 4-state non-augmented LMPC: pass dDev into Phi_w * w
        xMpc = xDev;
        if useDist
            wArg = dDev;
        else
            wArg = [];
        end
    end
end
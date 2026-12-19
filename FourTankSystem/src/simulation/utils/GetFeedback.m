function [hk, yk, zk] = GetFeedback(plantType, xk, p, cfg, rho, Atank)
    switch lower(plantType)
        case 'nonlinear'
            hk = FourTankSystemLevels(xk, p);
            yk = FourTankSystemSensor(xk, p);
            zk = FourTankSystemOutput(xk, p);
        case 'linear'
            xDev = xk - cfg.xss;
            hk   = xk(1:4) ./ (rho * Atank);
            yk   = cfg.yss + cfg.Cdisc * xDev;
            if isfield(cfg, 'Cz') && ~isempty(cfg.Cz)
                zk = cfg.zss + cfg.Cz * xDev;
            else
                zk = cfg.zss + cfg.Cdisc * xDev;
            end
        otherwise
            error('Unknown plantType: %s', plantType);
    end
end
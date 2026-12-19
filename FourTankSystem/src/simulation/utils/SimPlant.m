function xNext = SimPlant(plantType, xk, ukPhys, dkPhys, tk, dt, p, cfg, ds)
    switch lower(plantType)
        case 'nonlinear'
            [~, Xk] = ode15s(@(time, state) ModifiedFourTankSystem(time, state, ukPhys, p, dkPhys), ...
                             [tk, tk + dt], xk);
            xNext = Xk(end, :)';
        case 'linear'
            xDev = xk - cfg.xss;
            uDev = ukPhys - cfg.us;
            dDev = dkPhys - ds;
            xNextDev = cfg.Adisc * xDev + cfg.Bdisc * uDev;
            if isfield(cfg, 'Edisc') && ~isempty(cfg.Edisc)
                xNextDev = xNextDev + cfg.Edisc * dDev;
            end
            xNext = cfg.xss + xNextDev;
        otherwise
            error('Unknown plantType: %s', plantType);
    end
end
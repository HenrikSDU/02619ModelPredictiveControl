function kfState = KFPredict(kfType, kfState, tk, dt, ukPhys, p, cfg)
    switch lower(kfType)
        case 'cdekf'
            [kfState.xPred, kfState.Ppred] = CDEKFPredict( ...
                @f_a, @A_a, kfState.Ga_handle, tk, dt, ...
                kfState.xFilt, kfState.Pfilt, ukPhys, p);

        case 'kfstatic'
            ukDev = ukPhys - cfg.us;
            kfState.xPred = KalmanPredictStatic( ...
                kfState.xFilt, ukDev, cfg.Adisc, cfg.Bdisc);

        case 'kfdynamic'
            ukDev = ukPhys - cfg.us;
            [kfState.xPred, kfState.Ppred] = KalmanPredictDynamic( ...
                kfState.xFilt, kfState.Pfilt, ukDev, ...
                cfg.Adisc, cfg.Bdisc, cfg.Gdisc, cfg.kf.Q);

        case 'true'
            % No propagation needed
    end
end
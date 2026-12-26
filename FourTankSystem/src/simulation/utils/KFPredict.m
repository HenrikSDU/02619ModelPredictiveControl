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
        
        case 'augkf'
            ukDev = ukPhys - cfg.us;
            nx = size(cfg.Adisc, 1);
            nd = size(cfg.Edisc, 2);
            nu = size(cfg.Bdisc, 2);

            Aaug = [cfg.Adisc, cfg.Edisc; zeros(nd, nx), eye(nd)];
            Baug = [cfg.Bdisc; zeros(nd, nu)];
            Gaug = [zeros(nx, nd); eye(nd)];

            [kfState.xPred, kfState.Ppred] = KalmanPredictDynamic( ...
                kfState.xFilt, kfState.Pfilt, ukDev, ...
                Aaug, Baug, Gaug, cfg.kf.Q);



        case 'true'
            % No propagation needed
    end
end
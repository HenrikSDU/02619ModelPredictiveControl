function [kfState, xHat, dHat] = KFUpdate(kfType, kfState, yk, ~, xTrue, dTrue, p, cfg)
    switch lower(kfType)
        case 'cdekf'
            [kfState.xFilt, kfState.Pfilt] = CDEKFUpdate( ...
                @g_a, @C_a, kfState.xPred, kfState.Ppred, yk, cfg.R, p);
            xHat = kfState.xFilt(1:4);
            dHat = kfState.xFilt(5:6);

        case 'kfstatic'
            ykDev = yk - cfg.yss;
            [kfState.xFilt, ~] = KalmanUpdateStatic( ...
                kfState.xPred, ykDev, cfg.Cdisc, cfg.kf.KfxStatic);
            xHat = cfg.xss + kfState.xFilt;
            dHat = cfg.ds(:);

        case 'kfdynamic'
            ykDev = yk - cfg.yss;
            [kfState.xFilt, kfState.Pfilt, ~, ~, ~] = KalmanUpdateDynamic( ...
                kfState.xPred, kfState.Ppred, ykDev, cfg.Cdisc, cfg.R);
            xHat = cfg.xss + kfState.xFilt;
            dHat = cfg.ds(:);

        case 'augkf'
            ykDev = yk - cfg.yss;
            nd = numel(cfg.ds);
            Caug = [cfg.Cdisc, zeros(size(cfg.Cdisc, 1), nd)];

            [kfState.xFilt, kfState.Pfilt, ~, ~, ~] = KalmanUpdateDynamic( ...
                kfState.xPred, kfState.Ppred, ykDev, Caug, cfg.R);
            xHat = cfg.xss + kfState.xFilt(1:4);
            dHat = cfg.ds(:) + kfState.xFilt(5:6);



        case 'true'
            xHat = xTrue;
            dHat = dTrue;
    end
end
function kfParams = KFInit(kfType, x0, ds, cfg)
    nx = numel(cfg.xss);

    switch lower(kfType)
        case 'cdekf'
            kfParams.xPred     = cfg.kf.x0_est;
            kfParams.Ppred     = cfg.kf.P0;
            kfParams.xFilt     = cfg.kf.x0_est;
            kfParams.Pfilt     = cfg.kf.P0;
            kfParams.Ga_handle = @(xa, uk, theta) cfg.kf.sigma_a;

        case 'kfstatic'
            if isfield(cfg.kf, 'x0_est') && ~isempty(cfg.kf.x0_est)
                kfParams.xPred = cfg.kf.x0_est(:);
            else
                kfParams.xPred = zeros(nx, 1);
            end
            kfParams.xFilt = kfParams.xPred;

        case 'kfdynamic'
            if isfield(cfg.kf, 'x0_est') && ~isempty(cfg.kf.x0_est)
                kfParams.xPred = cfg.kf.x0_est(:);
            else
                kfParams.xPred = zeros(nx, 1);
            end
            kfParams.xFilt = kfParams.xPred;
            kfParams.Ppred = cfg.kf.P0;
            kfParams.Pfilt = cfg.kf.P0;

        case 'augkf'
            nx = numel(cfg.xss);
            nd = numel(cfg.ds);
            if isfield(cfg.kf, 'x0_est') && ~isempty(cfg.kf.x0_est)
                kfParams.xPred = cfg.kf.x0_est(:);
            else
                kfParams.xPred = zeros(nx + nd, 1);
            end
            kfParams.xFilt = kfParams.xPred;
            kfParams.Ppred = cfg.kf.P0;
            kfParams.Pfilt = cfg.kf.P0;


        case 'true'
            kfParams.x = x0(:);
            kfParams.d = ds;

        otherwise
            error('Unknown kfType: %s', kfType);
    end
end
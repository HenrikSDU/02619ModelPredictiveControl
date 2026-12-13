function V = V_ML_CDEKF(theta, t, U, Y, pFixed, cdekfParams, model)
    N  = numel(t);
    ny = size(Y, 1);

    % theta = [a1..a4 (1:4); A1..A4 (5:8); gamma1..gamma2 (9:10)]
    p       = pFixed;
    p(1:10) = theta(1:10);

    xPred    = cdekfParams.x0_est;
    PPred    = cdekfParams.P0;
    R        = cdekfParams.R;
    G_handle = @(x, uk, par) cdekfParams.sigma_a;

    V = 0.5 * N * ny * log(2 * pi);

    for k = 1:N
        [xFilt, PFilt, ~, e, Re, ~] = CDEKFUpdate(model.g, model.C, xPred, PPred, Y(:,k), R, p);

        [L, flag] = chol(Re, 'lower');
        if flag ~= 0 || any(isnan(e)) || any(isinf(e))
            V = 1e12;
            return;
        end

        logDetRe = 2 * sum(log(diag(L)));
        v_norm   = L \ e;
        V        = V + 0.5 * (logDetRe + (v_norm' * v_norm));

        if k < N
            dt = t(k+1) - t(k);
            [xPred, PPred] = CDEKFPredict(model.f, model.A, G_handle, t(k), dt, xFilt, PFilt, U(:,k), p);
            if any(isnan(xPred)) || any(isnan(PPred(:)))
                V = 1e12;
                return;
            end
        end
    end
end

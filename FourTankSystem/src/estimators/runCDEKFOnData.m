function [hEst, XaFiltered] = runCDEKFOnData(t, U, Y, p, cdekfParams)
    N         = numel(t);
    XaFiltered    = zeros(6, N);
    xPred     = cdekfParams.x0_est;
    PPred     = cdekfParams.P0;
    R         = cdekfParams.R;
    Ga_handle = @(xa, uk, par) cdekfParams.sigma_a;

    for k = 1:N
        [xFilt, PFiltered] = CDEKFUpdate(@g_a, @C_a, xPred, PPred, Y(:,k), R, p);
        XaFiltered(:, k)   = xFilt;
        if k < N
            dt = t(k+1) - t(k);
            [xPred, PPred] = CDEKFPredict(@f_a, @A_a, Ga_handle, t(k), dt, xFilt, PFiltered, U(:,k), p);
        end
    end
    hEst = XaFiltered(1:4, :) ./ (p(12) * p(5:8));
end
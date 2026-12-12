function V = V_ML(Ad, Bd, Gd, C, Y, u_step, dF, sigmaProc, sigmaMeas, Ts, N, ny)
    % Scale process and measurement noise covariances by 1/dF^2
    Q = (sigmaProc / dF)^2 * Ts * eye(2);
    R = (sigmaMeas / dF)^2 * eye(2);

    xPred = zeros(4, 1);
    PPred = 1e-6 * eye(4);
    V = 0.5 * N * ny * log(2 * pi);

    for k = 1:N
        [xFilt, PFilt, e, Re, ~] = KalmanUpdateDynamic(xPred, PPred, Y(:,k), C, R);
        V = V + 0.5 * (log(det(Re)) + e' * (Re \ e));

        if k < N
            [xPred, PPred] = KalmanPredictDynamic(xFilt, PFilt, u_step, Ad, Bd, Gd, Q);
        end
    end
end
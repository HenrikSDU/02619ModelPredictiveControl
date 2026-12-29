function [xPredictedNext, PpredictedNext] = CDEKFPredict(f, A, sigma_k, tk, Delta_t, xFiltered, Pfiltered, u, theta)
    % Time update (prediction) for Augmented CDEKF (states + disturbances)
    nx = length(xFiltered);

    z0 = [xFiltered; Pfiltered(:)];

    % Pack function handles and parameters into par
    par.theta = theta;
    par.f = f;
    par.A = A;
    par.sigma_k = sigma_k;
    par.nx = nx;

    % Solve ODEs numerically from tk to tkNext 
    [~, zNext] = ForwardEuler(@odeCDEKF, tk, z0, u, par, Delta_t);
    % rk4FixedStep(@odeCDEKF, tk, tkNext, z0, N_steps, u, par);

    zNext(1:4) = max(zNext(1:4), 0);
    
    % Unpack predicted augmented state and covariance
    xPredictedNext = zNext(1:nx);
    PpredictedNext = reshape(zNext(nx+1:end), nx, nx);

    % Enforce symmetry to prevent numerical drift
    PpredictedNext = 0.5 * (PpredictedNext + PpredictedNext');
end
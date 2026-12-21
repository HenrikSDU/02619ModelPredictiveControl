% function [xPredictedNext, PpredictedNext] = CDEKFPredict(fa, Aa, sigma_k, tk, Delta_t, xFiltered, Pfiltered, u, theta)
%     nxa = length(xFiltered);
%     z   = [xFiltered; Pfiltered(:)];
% 
%     par.theta = theta;
%     par.fa    = fa;
%     par.Aa    = Aa;
%     par.sigma_k    = sigma_k;
%     par.nxa   = nxa;
% 
%     % Sub-step integration (10 steps over Delta_t) for numerical stability
%     N_steps = 10;
%     dt_sub  = Delta_t / N_steps;
%     t_curr  = tk;
% 
%     for s = 1:N_steps
%         [t_curr, z] = ForwardEuler(@odeCDEKF, t_curr, z, u, par, dt_sub);
%         % Prevent non-physical negative tank masses during integration
%         z(1:4) = max(z(1:4), 0);
%     end
% 
%     xPredictedNext = z(1:nxa);
%     PpredictedNext = reshape(z(nxa+1:end), nxa, nxa);
%     PpredictedNext = 0.5 * (PpredictedNext + PpredictedNext');
% end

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

    % Internal integration steps; measurement interval is unchanged
    % maxInternalStep = 1;  % [s]
    % 
    % nSteps = ceil(Delta_t/maxInternalStep);
    % dt = Delta_t/nSteps;
    % 
    % zNext = z0;
    % 
    % for j = 1:nSteps
    % 
    %     time = tk+(j-1)*dt;
    % 
    %     [~,zNext] = ForwardEuler( ...
    %         @odeCDEKF,time,zNext,u,par,dt);
    % 
    % end
    % 
    %N_steps = 10;
    %[~, zNext] = rk4FixedStep(@odeCDEKF, tk, tk + Delta_t, z0, N_steps, u, par);

    zNext(1:4) = max(zNext(1:4), 0);
    
    % Unpack predicted augmented state and covariance
    xPredictedNext = zNext(1:nx);
    PpredictedNext = reshape(zNext(nx+1:end), nx, nx);

    % Enforce symmetry to prevent numerical drift
    PpredictedNext = 0.5 * (PpredictedNext + PpredictedNext');
end
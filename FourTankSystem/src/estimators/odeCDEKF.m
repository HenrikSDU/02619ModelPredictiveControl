function dzdt = odeCDEKF(~, z, u, par)
    % Coupled differential equations for Augmented CDEKF propagation
    nx = par.nx;
    x = z(1:nx);
    P = reshape(z(nx+1:end), nx, nx);
    
    % Drift, Jacobian, and diffusion matrix
    dxdt = par.f(x, u, par.theta);
    A = par.A(x, u, par.theta);
    sigma = par.sigma_k(x, u, par.theta); 
    
    % Continuous-time Lyapunov differential equation for covariance
    dPdt = A*P + P*A' + sigma*sigma';
    
    dzdt = [dxdt; dPdt(:)];
end
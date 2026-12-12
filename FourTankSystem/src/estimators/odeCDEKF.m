function dzdt = odeCDEKF(~, z, u, par)
    % Coupled differential equations for Augmented CDEKF propagation
    nxa = par.nxa;
    xa = z(1:nxa);
    P = reshape(z(nxa+1:end), nxa, nxa);
    
    % Drift, Jacobian, and diffusion matrix
    dxadt = par.fa(xa, u, par.theta);
    Aa = par.Aa(xa, u, par.theta);
    sigma = par.sigma_k(xa, u, par.theta); 
    
    % Continuous-time Lyapunov differential equation for covariance
    dPdt = Aa*P + P*Aa' + sigma*sigma';
    
    dzdt = [dxadt; dPdt(:)];
end
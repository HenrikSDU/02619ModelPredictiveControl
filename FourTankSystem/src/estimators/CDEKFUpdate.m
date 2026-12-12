function [xFiltered, Pfiltered, yPredicted, e, Re, K] = CDEKFUpdate(g_a, C_a, xPredicted, Ppredicted, yk, Rk, theta)
    % Measurement update (filtering) for Augmented CDEKF
    nxa = length(xPredicted);
    
    % 1. Predicted measurement and measurement Jacobian
    yPredicted = g_a(xPredicted, theta);
    Ck = C_a(xPredicted, theta);
    
    % 2. Innovation (measurement residual) and innovation covariance
    e = yk - yPredicted;
    Re = Ck * Ppredicted * Ck' + Rk;
    
    % 3. Kalman gain (using right matrix division '/' instead of inv(Re) for numerical stability)
    K = (Ppredicted * Ck') / Re;
    
    % 4. Updated state estimate and covariance (Joseph form for numerical stability)
    xFiltered = xPredicted + K * e;
    I_KC = eye(nxa) - K * Ck;
    Pfiltered = I_KC * Ppredicted * I_KC' + K * Rk * K';
    
    % Enforce symmetry to prevent numerical drift
    Pfiltered = 0.5 * (Pfiltered + Pfiltered');
end

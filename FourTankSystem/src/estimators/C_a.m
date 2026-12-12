function Ck = C_a(xPredicted, theta)
    % Analytical measurement Jacobian dg/dxa for Augmented CDEKF (2x6)
    % xPredicted is the 6x1 augmented state vector [x; d]
    
    rho = theta(12, 1);     % Density of water [g/cm3]
    A_tank = theta(5:8, 1); % Tank cross-sectional areas [cm2]
    
    % Partial derivatives dh_i / dx_i for tanks 1 and 2
    dh1_dx1 = 1 / (rho * A_tank(1));
    dh2_dx2 = 1 / (rho * A_tank(2));
    
    % Construct 2x6 Jacobian: [dg/dx, dg/dd]
    Ck = [ dh1_dx1,  0,        0, 0, 0, 0;
           0,        dh2_dx2,  0, 0, 0, 0 ];
end

function A_k = A(xa, ~, p)
    % Analytical Jacobian df_a/dx_a using local tank time constants T_i
    
    % Unpack states and parameters
    x = xa(1:4);
    a = p(1:4, 1);      % Pipe cross-sectional areas [cm2]
    A_tank = p(5:8, 1); % Tank cross-sectional areas [cm2]
    g = p(11, 1);       % Acceleration of gravity [cm/s2]
    %rho = p(12, 1);     % Density of water [g/cm3]
    
    % Tank levels (with a small floor to keep T_i > 0)
    h = max(FourTankSystemLevels(x, p), 1e-8);
    
    % Local time constants 
    T = (A_tank ./ a) .* sqrt(2 * h / g);
    
    % State Jacobian A 
    A_k = [ -1/T(1),  0,       1/T(3),  0;
           0,      -1/T(2),  0,       1/T(4);
           0,       0,      -1/T(3),  0;
           0,       0,       0,      -1/T(4) ];
       
end

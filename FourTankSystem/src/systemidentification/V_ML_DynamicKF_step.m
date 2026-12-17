function V_total = V_ML_DynamicKF_step(theta, t, S1, S2, dF1, dF2, sigmaProc, sigmaMeas, p)
    Ts = t(2) - t(1);
    N  = length(t);
    ny = 2;
    
    % Build continuous-time matrices from theta = [gamma1; gamma2; T1; T2; T3; T4]
    g1 = theta(1); g2 = theta(2);
    T1 = theta(3); T2 = theta(4); T3 = theta(5); T4 = theta(6);
    rho = p(12); Atank = p(5:8);

    Ac = [-1/T1,  0,     1/T3,  0;
           0,    -1/T2,  0,     1/T4;
           0,     0,    -1/T3,  0;
           0,     0,     0,    -1/T4];

    Bc = rho * [g1,    0;
                0,     g2;
                0,     1-g2;
                1-g1,  0];

    Ec = rho * [0, 0; 0, 0; 1, 0; 0, 1];
    C  = [1/(rho*Atank(1)), 0, 0, 0;
          0, 1/(rho*Atank(2)), 0, 0];

    % Exact ZOH discretization for Dynamic KF
    [Ad, BGd] = c2dzoh(Ac, [Bc, Ec], Ts);
    Bd = BGd(:, 1:2);
    Gd = BGd(:, 3:4);

    % Run Dynamic KF for both normalized step experiments
    V1 = V_ML(Ad, Bd, Gd, C, S1', [1; 0], dF1, sigmaProc, sigmaMeas, Ts, N, ny);
    V2 = V_ML(Ad, Bd, Gd, C, S2', [0; 1], dF2, sigmaProc, sigmaMeas, Ts, N, ny);

    V_total = V1 + V2;
end
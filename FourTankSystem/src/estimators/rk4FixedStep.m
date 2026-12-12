function [tNext, xNext] = rk4FixedStep(odeFun, t0, tf, x0, N_steps, u, theta)
    % Fixed-step 4th-order explicit Runge-Kutta integrator (s = 4 stages)
    % Implements equations (22a)-(22d) with fixed h for smooth PEM gradients
    
    h = (tf - t0) / N_steps;
    t = t0;
    x = x0;
    
    for n = 1:N_steps
        % Stage 1: c1 = 0
        T1 = t;
        X1 = x;
        k1 = odeFun(T1, X1, u, theta);
        
        % Stage 2: c2 = 1/2, a21 = 1/2
        T2 = t + 0.5*h;
        X2 = x + 0.5*h*k1;
        k2 = odeFun(T2, X2, u, theta);
        
        % Stage 3: c3 = 1/2, a32 = 1/2
        T3 = t + 0.5*h;
        X3 = x + 0.5*h*k2;
        k3 = odeFun(T3, X3, u, theta);
        
        % Stage 4: c4 = 1, a43 = 1
        T4 = t + h;
        X4 = x + h*k3;
        k4 = odeFun(T4, X4, u, theta);
        
        % Advance time (22c) and state (22d) with b = [1/6, 1/3, 1/3, 1/6]
        t = t + h;
        x = x + (h / 6) * (k1 + 2*k2 + 2*k3 + k4);
    end
    
    tNext = t;
    xNext = x;
end

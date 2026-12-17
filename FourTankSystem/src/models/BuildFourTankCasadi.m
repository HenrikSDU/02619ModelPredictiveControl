function model = BuildFourTankCasadi(p)

    import casadi.*

    % Parameters
    a     = p(1:4);
    Atank = p(5:8);
    gamma = p(9:10);
    g     = p(11);
    rho   = p(12);

    % Symbolic variables
    x = SX.sym('x', 4);   % Tank masses [g]
    u = SX.sym('u', 2);   % Pump flows [cm^3/s]
    d = SX.sym('d', 2);   % Disturbance flows [cm^3/s]

    % Levels and outlet flows
    h = x ./ (rho * Atank);
    q = a .* sqrt(2 * g * h);

    % Mass balances
    xdot = rho * [
        gamma(1)*u(1)     + q(3) - q(1);
        gamma(2)*u(2)     + q(4) - q(2);
        (1-gamma(2))*u(2) + d(1) - q(3);
        (1-gamma(1))*u(1) + d(2) - q(4)
    ];

    % Controlled levels
    z = h(1:2);

    % CasADi functions
    model.f = Function('fourTankDynamics', {x,u,d}, {xdot});
    model.h = Function('fourTankOutput', {x}, {z});

end
function F = BuildFourTankDiscreteCasadi(model, Ts, nSubsteps)

    import casadi.*

    x = SX.sym('x', 4);
    u = SX.sym('u', 2);
    d = SX.sym('d', 2);

    dt = Ts / nSubsteps;
    xNext = x;

    for j = 1:nSubsteps

        k1 = model.f(xNext,           u, d);
        k2 = model.f(xNext+dt/2*k1,    u, d);
        k3 = model.f(xNext+dt/2*k2,    u, d);
        k4 = model.f(xNext+dt*k3,      u, d);

        xNext = xNext + dt/6 * (k1 + 2*k2 + 2*k3 + k4);

    end

    F = Function('fourTankDiscrete', {x,u,d}, {xNext});

end
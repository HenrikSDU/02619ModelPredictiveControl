function [tNext, xNext] = ForwardEuler(odeFun, t0, x0, u, theta, Delta_t)
    xNext = x0 + odeFun(t0,x0,u,theta) * Delta_t;
    tNext = t0 + Delta_t;
end 
function xdot = f(x, u, d, p)
    xdot = ModifiedFourTankSystem(0, x, u, p, d);
end

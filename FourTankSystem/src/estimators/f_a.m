function xa_dot = f_a(xa, u, p)
    % Unpack states (tanks 1-4) and disturbances (d1, d2)
    x = xa(1:4);
    d = xa(5:6);
    
    % Evaluate original system dynamics (t is unused, so pass 0)
    xdot = ModifiedFourTankSystem(0, x, u, p, d);
    
    % Augmented drift: [xdot; d_dot] with zero drift for disturbances
    xa_dot = [xdot; zeros(2, 1)];
end

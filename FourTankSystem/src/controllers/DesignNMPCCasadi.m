function mpc = DesignNMPCCasadi(model, F, Npred, Wz, Wdu, umin, umax)

    import casadi.*

    nu = 2;
    nz = 2;

    opti = Opti();

    % Decision variables: absolute pump flows
    U = opti.variable(nu, Npred);

    % Parameters: updated at each control instant
    xInitial = opti.parameter(4, 1);
    d        = opti.parameter(2, 1);
    R        = opti.parameter(nz, Npred);
    uPrevious = opti.parameter(nu, 1);

    % Predictions and objective
    x = xInitial;
    uLast = uPrevious;

    Z = MX.zeros(nz, Npred);
    J = 0;

    for j = 1:Npred

        % Predict the next state and controlled levels
        x = F(x, U(:,j), d);
        Z(:,j) = model.h(x);

        % Tracking error and input movement
        ez = Wz * (Z(:,j) - R(:,j));
        du = Wdu * (U(:,j) - uLast);

        J = J + 0.5*(ez'*ez) + 0.5*(du'*du);

        uLast = U(:,j);

    end

    opti.minimize(J);

    % Pump bounds
    lowerBounds = repmat(umin(:), 1, Npred);
    upperBounds = repmat(umax(:), 1, Npred);

    opti.subject_to(U(:) >= lowerBounds(:));
    opti.subject_to(U(:) <= upperBounds(:));

    % Solver
    pluginOptions = struct();
    pluginOptions.print_time = false;

    solverOptions = struct();
    solverOptions.print_level = 0;
    solverOptions.max_iter = 300;
    solverOptions.tol = 1e-6;

    opti.solver('ipopt', pluginOptions, solverOptions);

    % Store the problem and its symbolic handles
    mpc.opti = opti;
    mpc.U = U;
    mpc.Z = Z;
    mpc.J = J;

    mpc.xInitial = xInitial;
    mpc.d = d;
    mpc.R = R;
    mpc.uPrevious = uPrevious;

    mpc.Npred = Npred;

end
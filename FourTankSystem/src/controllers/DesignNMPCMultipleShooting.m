function mpc = DesignNMPCMultipleShooting(model, F, Npred, Wz, Wdu, umin, umax)

    import casadi.*

    opti = Opti();

    % Decision variables
    U = opti.variable(2, Npred);
    X = opti.variable(4, Npred+1);

    % Parameters
    xInitial  = opti.parameter(4,1);
    d         = opti.parameter(2,1);
    R         = opti.parameter(2,Npred);
    uPrevious = opti.parameter(2,1);

    % Initial-state constraint
    opti.subject_to(X(:,1) == xInitial);

    % Predictions, dynamics constraints and cost
    Z = MX.zeros(2,Npred);
    J = 0;

    uLast = uPrevious;

    for j = 1:Npred

        % Link two consecutive state variables
        opti.subject_to(X(:,j+1) == F(X(:,j),U(:,j),d));

        % Future controlled levels
        Z(:,j) = model.h(X(:,j+1));

        ez = Wz * (Z(:,j)-R(:,j));
        du = Wdu * (U(:,j)-uLast);

        J = J + 0.5*(ez'*ez) + 0.5*(du'*du);

        uLast = U(:,j);

    end

    opti.minimize(J);

    % Input bounds
    lowerBounds = repmat(umin(:),1,Npred);
    upperBounds = repmat(umax(:),1,Npred);

    opti.subject_to(U(:) >= lowerBounds(:));
    opti.subject_to(U(:) <= upperBounds(:));

    % Positive masses: domain of the square-root flow model
    opti.subject_to(X(:) >= 1e-8);

    % Solver
    pluginOptions = struct();
    pluginOptions.print_time = false;

    solverOptions = struct();
    solverOptions.print_level = 0;
    solverOptions.max_iter = 300;
    solverOptions.tol = 1e-6;

    opti.solver('ipopt',pluginOptions,solverOptions);

    % Store problem
    mpc.opti = opti;

    mpc.U = U;
    mpc.X = X;
    mpc.Z = Z;
    mpc.J = J;

    mpc.xInitial = xInitial;
    mpc.d = d;
    mpc.R = R;
    mpc.uPrevious = uPrevious;

    mpc.F = F;
    mpc.Npred = Npred;

end
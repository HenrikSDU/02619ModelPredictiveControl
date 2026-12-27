function mpc = DesignNonlinearEconomicMPC(model,F,N,rho,uMin,uMax,duMin,duMax)
% Design a soft economic MPC with the nonlinear four-tank model.
% All variables are physical values, not deviations from the operating point.
%
%   min  sum rho'*v_k + sum c_k'*u_k
%   s.t. x_{k+1} = F(x_k,u_k,d),  y_k = h(x_k)
%        uMin <= u_k <= uMax,  duMin <= u_k - u_{k-1} <= duMax
%        y_k >= r_k - v_k,  v_k >= 0
%
% model and F come from BuildFourTankCasadi and BuildFourTankDiscreteCasadi.
% duMin and duMax are changes in flow per sample.

    import casadi.*

    opti = Opti();

    % Decision variables (multiple shooting, as in the tracking NMPC)
    U = opti.variable(2,N);
    X = opti.variable(4,N+1);
    V = opti.variable(2,N);

    % Parameters
    xInitial  = opti.parameter(4,1);
    d         = opti.parameter(2,1);
    R         = opti.parameter(2,N);     % Minimum levels [cm]
    c         = opti.parameter(2,N);     % Pumping cost
    uPrevious = opti.parameter(2,1);

    opti.subject_to(X(:,1) == xInitial);

    J     = 0;
    uLast = uPrevious;

    for j = 1:N
        % Nonlinear dynamics
        opti.subject_to(X(:,j+1) == F(X(:,j),U(:,j),d));

        % Input bounds and rate limits
        opti.subject_to(U(:,j) >= uMin(:));
        opti.subject_to(U(:,j) <= uMax(:));
        opti.subject_to(U(:,j) - uLast >= duMin(:));
        opti.subject_to(U(:,j) - uLast <= duMax(:));

        % Soft minimum levels
        opti.subject_to(model.h(X(:,j+1)) + V(:,j) >= R(:,j));
        opti.subject_to(V(:,j) >= 0);

        % Pumping cost and slack penalty
        J = J + c(:,j)'*U(:,j) + rho(:)'*V(:,j);

        uLast = U(:,j);
    end

    opti.minimize(J);

    % Positive masses: domain of the square-root flow model
    opti.subject_to(X(:) >= 1e-8);

    % Solver
    pluginOptions = struct();
    pluginOptions.print_time = false;

    solverOptions = struct();
    solverOptions.print_level = 0;
    solverOptions.sb = 'yes';
    solverOptions.max_iter = 500;
    solverOptions.tol = 1e-6;

    opti.solver('ipopt',pluginOptions,solverOptions);

    % Store the problem
    mpc.opti = opti;
    mpc.U = U;
    mpc.X = X;
    mpc.V = V;
    mpc.J = J;

    mpc.xInitial = xInitial;
    mpc.d = d;
    mpc.R = R;
    mpc.c = c;
    mpc.uPrevious = uPrevious;

    mpc.F = F;
    mpc.h = model.h;
    mpc.N = N;

end

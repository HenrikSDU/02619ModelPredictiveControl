function [u, Uoptimal, Zpred, info] = ComputeNMPCCasadi( ...
    mpc, xCurrent, dCurrent, R, uPrevious, Uinit)

    opti = mpc.opti;

    % Update numerical parameters
    opti.set_value(mpc.xInitial, xCurrent);
    opti.set_value(mpc.d, dCurrent);
    opti.set_value(mpc.R, R);
    opti.set_value(mpc.uPrevious, uPrevious);

    % Initial guess for the command sequence
    opti.set_initial(mpc.U, Uinit);

    % Solve
    timer = tic;
    solution = opti.solve();
    info.solveTime = toc(timer);

    % Extract numerical results
    Uoptimal = solution.value(mpc.U);
    Zpred = solution.value(mpc.Z);

    % Only the first command will be applied
    u = Uoptimal(:,1);

    info.cost = solution.value(mpc.J);

    stats = solution.stats();
    info.success = stats.success;
    info.status = stats.return_status;

end
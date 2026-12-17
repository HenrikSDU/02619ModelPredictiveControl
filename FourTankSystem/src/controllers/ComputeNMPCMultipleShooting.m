function [u,Uoptimal,Zpred,info] = ComputeNMPCMultipleShooting( ...
    mpc,xCurrent,dCurrent,R,uPrevious,Uinit)

    opti = mpc.opti;

    % Update parameters
    opti.set_value(mpc.xInitial,xCurrent);
    opti.set_value(mpc.d,dCurrent);
    opti.set_value(mpc.R,R);
    opti.set_value(mpc.uPrevious,uPrevious);

    % Initialize commands
    opti.set_initial(mpc.U,Uinit);

    % Initialize states consistently with the commands
    Xinit = zeros(4,mpc.Npred+1);
    Xinit(:,1) = xCurrent;

    for j = 1:mpc.Npred
        Xinit(:,j+1) = full( ...
            mpc.F(Xinit(:,j),Uinit(:,j),dCurrent));
    end

    opti.set_initial(mpc.X,Xinit);

    % Solve
    timer = tic;
    solution = opti.solve();
    info.solveTime = toc(timer);

    % Extract results
    Uoptimal = solution.value(mpc.U);
    Zpred = solution.value(mpc.Z);

    u = Uoptimal(:,1);

    info.cost = solution.value(mpc.J);
    info.Xpred = solution.value(mpc.X);

    stats = solution.stats();

    info.success = stats.success;
    info.status = stats.return_status;
    info.iterations = stats.iter_count;

    % Check dynamic consistency of the solution
    maxResidual = 0;

    for j = 1:mpc.Npred

        xNext = full(mpc.F( ...
            info.Xpred(:,j),Uoptimal(:,j),dCurrent));

        residual = info.Xpred(:,j+1)-xNext;

        maxResidual = max(maxResidual,norm(residual,inf));

    end

    info.dynamicResidual = maxResidual;

end
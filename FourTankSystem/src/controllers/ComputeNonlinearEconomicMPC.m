function [u,Uk,Yk,Vk,info] = ComputeNonlinearEconomicMPC( ...
    mpc,xCurrent,dCurrent,R,c,uPrevious,Uinit)
    % Solve the nonlinear economic MPC problem and return the first command.
    % R and c are 2-by-N: minimum levels and pumping cost over the horizon.

    N    = mpc.N;
    opti = mpc.opti;

    % Update parameters
    opti.set_value(mpc.xInitial,xCurrent);
    opti.set_value(mpc.d,dCurrent);
    opti.set_value(mpc.R,R);
    opti.set_value(mpc.c,c);
    opti.set_value(mpc.uPrevious,uPrevious);

    % Initial guess: simulate the model with the initial input plan
    Xinit = zeros(4,N+1);
    Vinit = zeros(2,N);
    Xinit(:,1) = xCurrent;

    for j = 1:N
        Xinit(:,j+1) = full(mpc.F(Xinit(:,j),Uinit(:,j),dCurrent));
        Vinit(:,j)   = max(0,R(:,j) - full(mpc.h(Xinit(:,j+1))));
    end

    opti.set_initial(mpc.U,Uinit);
    opti.set_initial(mpc.X,Xinit);
    opti.set_initial(mpc.V,Vinit);

    % Solve
    timer = tic;
    solution = opti.solve();
    info.solveTime = toc(timer);

    % Extract results
    Uk = solution.value(mpc.U);
    Vk = solution.value(mpc.V);
    Xk = solution.value(mpc.X);
    u  = Uk(:,1);

    Yk = zeros(2,N);
    for j = 1:N
        Yk(:,j) = full(mpc.h(Xk(:,j+1)));
    end

    info.cost = solution.value(mpc.J);
    info.Xpred = Xk;

end

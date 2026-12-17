function [u,Uoptimal,Zpred,info] = ComputeNMPC( ...
    x0,d,p,Ts,R,uPrevious,Wz,Wdu,umin,umax,Uinit)
    % All quantities are absolute values.
    %
    % R     : 2-by-N reference trajectory [cm]
    % Uinit : 2-by-N initial guess for pump flows [cm^3/s]

    nu = 2;
    N = size(R,2);

    % fmincon uses one column vector of decision variables:
    % [F1_0; F2_0; F1_1; F2_1; ...]
    decisionInitial = Uinit(:);

    lowerBounds = repmat(umin(:),N,1);
    upperBounds = repmat(umax(:),N,1);

    objective = @(decision) NMPCCost( ...
        reshape(decision,nu,N), ...
        x0,d,p,Ts,R,uPrevious,Wz,Wdu);

    options = optimoptions('fmincon', ...
        'Algorithm','sqp', ...
        'Display','off', ...
        'MaxIterations',300, ...
        'MaxFunctionEvaluations',30000);

    % Only pump-flow bounds are imposed
    [decision,J,exitflag,output] = fmincon( ...
        objective,decisionInitial, ...
        [],[],[],[],lowerBounds,upperBounds,[],options);

    info.cost = J;
    info.exitflag = exitflag;
    info.output = output;
    info.success = exitflag > 0;

    if exitflag == 0
        warning('NMPC:NotConverged', ...
            'Optimization stopped before convergence: %s',output.message);
    elseif exitflag < 0
        error('NMPC optimization failed: %s',output.message);
    end

    Uoptimal = reshape(decision,nu,N);

    % First command to apply
    u = Uoptimal(:,1);

    % Predicted outputs under the optimal sequence
    [~,Zpred] = PredictNMPC(x0,Uoptimal,d,p,Ts);

end
function result = SimulatePIDTrial( ...
    t,x0,p,us,zReference,D,V, ...
    Kp,Ti,Td,umin,umax,controllerType)

    % D: 2-by-N absolute disturbance flows [cm^3/s]
    % V: 2-by-N measurement-noise samples [cm]
    % zReference: 2-by-N absolute level references [cm]

    N = numel(t);

    X = zeros(4,N);
    Y = zeros(2,N);
    Z = zeros(2,N);
    U = zeros(2,N-1);

    X(:,1) = x0;

    % Reset controller memory for each trial
    iState = zeros(2,1);

    % Initialize derivative memory with the first measurement
    yPrevious = FourTankSystemSensor(x0,p) + V(:,1);

    for k = 1:N

        % True controlled levels
        Z(:,k) = FourTankSystemOutput(X(:,k),p);

        % Measurements: use the pre-generated noise
        Y(:,k) = FourTankSystemSensor(X(:,k),p) + V(:,k);

        if k < N

            Ts = t(k+1)-t(k);

            [uk,iState,yPrevious] = PIDControl( ...
                iState,yPrevious,zReference(:,k),Y(:,k), ...
                us,Kp,Ti,Td,Ts,umin,umax,controllerType);

            U(:,k) = uk;

            dk = D(:,k);

            [~,Xinterval] = ode15s( ...
                @(time,state) ModifiedFourTankSystem( ...
                    time,state,uk,p,dk), ...
                [t(k),t(k+1)],X(:,k));

            X(:,k+1) = Xinterval(end,:)';
        end
    end

    result.X = X;
    result.Y = Y;
    result.Z = Z;
    result.U = U;

end
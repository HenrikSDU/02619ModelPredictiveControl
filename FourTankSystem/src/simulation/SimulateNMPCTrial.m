function out = SimulateNMPCTrial(cfg,mpc,seedDisturbance,seedMeasurement)

    t = cfg.t;
    N = numel(t);

    % Generate the true disturbances
    [D,~,~] = GenerateDisturbances( ...
        t,cfg.Ts,cfg.disturbanceType,seedDisturbance);

    % Align the generator's nominal flows with the operating point.
    % Subtract its nominal values, not the sample mean.
    [Dnominal,~,~] = GenerateDisturbances( ...
        t,cfg.Ts,'fixed',seedDisturbance);

    D = D-Dnominal+cfg.dNominal;

    % Independent measurement-noise sequence
    rng(seedMeasurement);

    % Allocate trajectories

    X = zeros(4,N);
    Z = zeros(2,N);
    Y = zeros(2,N);

    Xa = zeros(6,N);
    U = zeros(2,N-1);

    controllerTime = zeros(N-1,1);
    cycleTime = zeros(N-1,1);

    % Reset plant, estimator and controller

    X(:,1) = cfg.xss;

    xPredicted = cfg.x0Estimated;
    Ppredicted = cfg.P0;

    uPrevious = cfg.us;
    Uinit = repmat(cfg.us,1,cfg.Npred);

    Rreference = repmat(cfg.zReference,1,cfg.Npred);

    Ga = @(xa,uk,p) cfg.SigmaA;

    optionsODE = odeset('RelTol',1e-8,'AbsTol',1e-8);

    % Closed-loop simulation

    for k = 1:N

        Z(:,k) = FourTankSystemOutput(X(:,k),cfg.pPlant);

        Y(:,k) = FourTankSystemSensorNoise( ...
            X(:,k),cfg.pPlant,cfg.Rmeasurement);

        % Start timing the estimator/controller cycle
        cycleTimer = tic;

        [xFiltered,Pfiltered] = CDEKFUpdate( ...
            @g_a,@C_a,xPredicted,Ppredicted, ...
            Y(:,k),cfg.Rmeasurement,cfg.pModel);

        if any(~isfinite(xFiltered)) || ...
           any(~isfinite(Pfiltered(:))) || ...
           any(xFiltered(1:4) <= 0)

            error('Invalid EKF estimate at sample %d.',k);
        end

        covarianceScale = max(1,norm(Pfiltered,2));

        if min(eig(Pfiltered)) < -1e-10*covarianceScale
            error('Invalid filtered covariance at sample %d.',k);
        end

        Xa(:,k) = xFiltered;

        if k < N

            % NMPC uses estimates only

            controllerTimer = tic;

            [uk,Uoptimal,~,info] = ComputeNMPCMultipleShooting( ...
                mpc,xFiltered(1:4),xFiltered(5:6), ...
                Rreference,uPrevious,Uinit);

            controllerTime(k) = toc(controllerTimer);

            if ~info.success
                error('NMPC failed at step %d: %s',k,info.status);
            end

            lowerBounds = repmat(cfg.umin,1,cfg.Npred);
            upperBounds = repmat(cfg.umax,1,cfg.Npred);

            if any(~isfinite(Uoptimal(:))) || ...
               any(Uoptimal(:) < lowerBounds(:)-1e-5) || ...
               any(Uoptimal(:) > upperBounds(:)+1e-5)

                error('Invalid NMPC commands at step %d.',k);
            end

            U(:,k) = uk;

            % EKF prediction with the applied command

            [xPredicted,Ppredicted] = CDEKFPredict( ...
                @f_a,@A_a,Ga,t(k),cfg.Ts, ...
                xFiltered,Pfiltered,uk,cfg.pModel);

            if any(~isfinite(xPredicted)) || ...
               any(~isfinite(Ppredicted(:)))

                error('Invalid EKF prediction at step %d.',k);
            end

            covarianceScale = max(1,norm(Ppredicted,2));

            if min(eig(Ppredicted)) < -1e-10*covarianceScale
                error('Invalid predicted covariance at step %d.',k);
            end

            uPrevious = uk;
            Uinit = [Uoptimal(:,2:end),Uoptimal(:,end)];

            cycleTime(k) = toc(cycleTimer);

            % Physical plant: outside estimator/controller timing

            dk = D(:,k);

            [~,Xinterval] = ode15s( ...
                @(time,state) ModifiedFourTankSystem( ...
                    time,state,uk,cfg.pPlant,dk), ...
                [t(k),t(k+1)],X(:,k),optionsODE);

            X(:,k+1) = Xinterval(end,:)';

        end
    end

    % Indicators after the initial transient

    idx = t >= cfg.evaluationStart;
    idxControl = t(1:end-1) >= cfg.evaluationStart;

    trackingError = Z(:,idx)-cfg.zReference;
    disturbanceError = Xa(5:6,idx)-D(:,idx);

    deltaU = diff([cfg.us,U],1,2);

    out.RMSEtracking = sqrt(mean(trackingError.^2,2));
    out.meanTrackingError = mean(trackingError,2);

    out.RMSEdisturbance = sqrt(mean(disturbanceError.^2,2));

    out.totalVariation = sum(abs(deltaU(:,idxControl)),2);

    out.meanControllerTime = mean(controllerTime);
    out.maxControllerTime = max(controllerTime);

    out.meanCycleTime = mean(cycleTime);
    out.maxCycleTime = max(cycleTime);
    out.deadlineMisses = sum(cycleTime > cfg.Ts);

    % Keep trajectories for plots

    out.t = t;
    out.X = X;
    out.Z = Z;
    out.Y = Y;
    out.Xa = Xa;
    out.U = U;
    out.D = D;

end
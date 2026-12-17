clear;
clc;
close all;

%% Physical parameters and operating point

pPlant = FourTankStandardParams();
pModel = pPlant;

[us,dNominal] = FourTankOperatingInputs();

[xss,residual,exitflag] = fsolve( ...
    @(x) ModifiedFourTankSystemWrap(x,us,pPlant,dNominal), ...
    [12000;9000;5000;2500], ...
    optimoptions('fsolve','Display','off'));

assert(exitflag > 0 && norm(residual,inf) < 1e-6 ...
       && all(xss > 0), ...
       'A physical equilibrium was not found.');

zss = FourTankSystemOutput(xss,pPlant);

%% NMPC settings

Ts = 5;
Npred = 20;
nSubsteps = 5;

Wz = eye(2);
Wdu = sqrt(1e-3)*eye(2);

umin = [0;0];
umax = [1000;1000];

zReference = zss+[2;1];
Rreference = repmat(zReference,1,Npred);

model = BuildFourTankCasadi(pModel);
F = BuildFourTankDiscreteCasadi(model,Ts,nSubsteps);

mpc = DesignNMPCMultipleShooting( ...
    model,F,Npred,Wz,Wdu,umin,umax);

%% EKF settings

sigmaMeasurement = 0.1;             % [cm]
Rmeasurement = sigmaMeasurement^2*eye(2);

% Initial uncertainty in masses and disturbance flows
sigmaH0 = ones(4,1);                 % [cm]
sigmaD0 = [5;5];                     % [cm^3/s]

rhoModel = pModel(12);
AtankModel = pModel(5:8);

sigmaMass0 = rhoModel*AtankModel.*sigmaH0;

Ppredicted = diag([sigmaMass0.^2; sigmaD0.^2]);

% Disturbance random-walk diffusion:
% flow units / sqrt(s)
sigmaDisturbance = [0.2;0.2];

SigmaA = [zeros(4,2);
          diag(sigmaDisturbance)];

Ga_handle = @(xa,uk,p) SigmaA;

% Deliberately imperfect initial estimate
massError0 = rhoModel*AtankModel.*[0.5;-0.5;0.5;-0.5];

xPredicted = [
    xss+massError0;
    dNominal+[3;-3]
];

%% Simulation settings

simulationTime = 10*60;

t = (0:Ts:simulationTime)';
N = numel(t);

rng(1);

% True stochastic disturbances
disturbanceType = 'langevin';
seedDisturbance = 10;

[Dplant,~,~] = GenerateDisturbances( ...
    t,Ts,disturbanceType,seedDisturbance);

% Independent, reproducible measurement noise
rng(100);

X = zeros(4,N);
Z = zeros(2,N);
Y = zeros(2,N);

XaFiltered = zeros(6,N);
PaFiltered = zeros(6,6,N);

U = zeros(2,N-1);

solveTime = zeros(N-1,1);
optimalCost = zeros(N-1,1);
solverStatus = cell(N-1,1);

X(:,1) = xss;

uPrevious = us;
Uinit = repmat(us,1,Npred);

optionsODE = odeset('RelTol',1e-8,'AbsTol',1e-8);

%% Closed-loop simulation

for k = 1:N

    % Physical outputs and noisy measurements
    Z(:,k) = FourTankSystemOutput(X(:,k),pPlant);

    Y(:,k) = FourTankSystemSensorNoise( ...
        X(:,k),pPlant,Rmeasurement);

    % Correct EKF estimates with the current measurement
    [xFiltered,Pfiltered] = CDEKFUpdate( ...
        @g_a,@C_a,xPredicted,Ppredicted, ...
        Y(:,k),Rmeasurement,pModel);

    XaFiltered(:,k) = xFiltered;
    PaFiltered(:,:,k) = Pfiltered;

    if k < N

        % NMPC receives estimated states and disturbances
        xEstimated = xFiltered(1:4);
        dEstimated = xFiltered(5:6);

        timer = tic;

        [uk,Uoptimal,~,info] = ComputeNMPCMultipleShooting( ...
            mpc,xEstimated,dEstimated,Rreference, ...
            uPrevious,Uinit);

        solveTime(k) = toc(timer);

        if ~info.success
            error('NMPC failed at step %d: %s',k,info.status);
        end

        tolerance = 1e-5;
        lowerBounds = repmat(umin,1,Npred);
        upperBounds = repmat(umax,1,Npred);

        if any(~isfinite(Uoptimal(:))) || ...
           any(Uoptimal(:) < lowerBounds(:)-tolerance) || ...
           any(Uoptimal(:) > upperBounds(:)+tolerance)

            error('Invalid NMPC commands at step %d.',k);
        end

        U(:,k) = uk;
        optimalCost(k) = info.cost;
        solverStatus{k} = info.status;

        % Simulate the physical plant with its true disturbances
        dk = Dplant(:,k);

        [~,Xinterval] = ode15s( ...
            @(time,state) ModifiedFourTankSystem( ...
                time,state,uk,pPlant,dk), ...
            [t(k),t(k+1)],X(:,k),optionsODE);

        X(:,k+1) = Xinterval(end,:)';

        % Predict EKF estimates using the applied command
        [xPredicted,Ppredicted] = CDEKFPredict( ...
            @f_a,@A_a,Ga_handle,t(k),Ts, ...
            xFiltered,Pfiltered,uk,pModel);

        % Diagnose the covariance returned by the prediction
        Psym = (Ppredicted+Ppredicted')/2;
        
        lambdaMin = min(eig(Psym));
        relativeLambdaMin = lambdaMin/max(1,norm(Psym,2));

        % Initialize the next NMPC optimization
        uPrevious = uk;
        Uinit = [Uoptimal(:,2:end),Uoptimal(:,end)];

    end

end

%% Convert masses into levels

rhoPlant = pPlant(12);
AtankPlant = pPlant(5:8);

Htrue = X./(rhoPlant*AtankPlant);
Hestimated = XaFiltered(1:4,:)./(rhoModel*AtankModel);

Destimated = XaFiltered(5:6,:);

%% Tracking and estimation indicators

trackingError = Z-zReference;

RMSEtracking = sqrt(mean(trackingError.^2,2));
FinalTrackingError = trackingError(:,end);

Level = {'h1';'h2'};

disp(table(Level,RMSEtracking,FinalTrackingError));

RMSElevelEstimation = sqrt(mean( ...
    (Hestimated-Htrue).^2,2));

Tank = (1:4)';

disp(table(Tank,RMSElevelEstimation));

RMSEdisturbanceEstimation = sqrt(mean( ...
    (Destimated-Dplant).^2,2));

Disturbance = {'F3';'F4'};

disp(table(Disturbance,RMSEdisturbanceEstimation));

fprintf('Mean controller time: %.3f s\n',mean(solveTime));
fprintf('Maximum controller time: %.3f s\n',max(solveTime));
fprintf('Controller calls exceeding Ts: %d\n',sum(solveTime > Ts));

%% Controlled levels and applied commands

figure('Color','w');

for i = 1:2

    subplot(2,2,i);

    plot(t/60,Z(i,:),'LineWidth',1.5);
    hold on;

    plot(t/60,Hestimated(i,:),'--','LineWidth',1.2);

    yline(zReference(i),'k:','LineWidth',1.2);

    xlabel('Time [min]');
    ylabel(sprintf('h_%d [cm]',i));
    legend('True','Estimated','Reference','Location','best');
    grid on;

    subplot(2,2,2+i);

    stairs(t/60,[U(i,:),U(i,end)],'LineWidth',1.4);
    hold on;

    yline(us(i),'k:');

    xlabel('Time [min]');
    ylabel(sprintf('F_%d [cm^3/s]',i));
    legend('Applied flow','Nominal flow','Location','best');
    grid on;

end

sgtitle('Multiple-shooting NMPC with CD-EKF');

%% All tank-level estimates

figure('Color','w');

for i = 1:4

    subplot(2,2,i);

    plot(t/60,Htrue(i,:),'LineWidth',1.4);
    hold on;

    plot(t/60,Hestimated(i,:),'--','LineWidth',1.3);

    xlabel('Time [min]');
    ylabel(sprintf('h_%d [cm]',i));
    legend('True','Estimated','Location','best');
    grid on;

end

sgtitle('CD-EKF: tank-level estimation');

%% Disturbance estimates

figure('Color','w');

for i = 1:2

    subplot(2,1,i);

    plot(t/60,Dplant(i,:),'k','LineWidth',1.4);
    hold on;

    plot(t/60,Destimated(i,:),'--','LineWidth',1.4);

    xlabel('Time [min]');
    ylabel(sprintf('F_%d [cm^3/s]',i+2));
    legend('True','Estimated','Location','best');
    grid on;

end

sgtitle('CD-EKF: disturbance estimation');
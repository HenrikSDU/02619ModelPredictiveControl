clear;
clc;
close all;

%% Model and nominal equilibrium

p = FourTankStandardParams();
[us,dMean] = FourTankOperatingInputs();

xGuess = [12000;9000;5000;2500];

[xss,~,exitflag] = fsolve( ...
    @(x) ModifiedFourTankSystemWrap(x,us,p,dMean), ...
    xGuess,optimoptions('fsolve','Display','off'));

assert(exitflag > 0 && all(xss > 0), ...
       'A physical equilibrium was not found.');

zss = FourTankSystemOutput(xss,p);

%% Common simulation scenario

Ts = 5;
t = (0:Ts:20*60)';
N = numel(t);

% Start every trial at the same equilibrium
x0 = xss;

% Change the reference after 2 minutes
zReference = repmat(zss,1,N);
zReference(:,t >= 2*60) = repmat( ...
    zss+[2;1],1,sum(t >= 2*60));

% Evaluate tracking after the reference change
trackingWindow = t >= 2*60;

% Evaluate mean error over the last 5 minutes
finalWindow = t >= t(end)-5*60;

%% Noise settings

sigmaProcess = 5;        % Disturbance-flow standard deviation
sigmaMeasurement = 0.1;  % Measurement standard deviation [cm]

%% Controllers

controllerTypes = {'P','PI','PID'};
nControllers = numel(controllerTypes);

Kp = [10;10];

TiPI = [40;40];
TiPID = [40;40];
TdPID = [5;5];

umin = [0;0];
umax = [1000;1000];

%% Monte Carlo settings

nRuns = 20;
baseSeed = 100;

% Dimensions: output, time, trial, controller
Zall = zeros(2,N,nRuns,nControllers);

% Dimensions: pump, interval, trial, controller
Uall = zeros(2,N-1,nRuns,nControllers);

% Dimensions: output/pump, trial, controller
RMSE = zeros(2,nRuns,nControllers);
Bias = zeros(2,nRuns,nControllers);
SaturationPct = zeros(2,nRuns,nControllers);
TotalVariation = zeros(2,nRuns,nControllers);

%% Monte Carlo experiments

disturbanceType = 'piecewise';

for run = 1:nRuns

    seed = baseSeed + run;

    % Same disturbance sequence for all controllers in this trial
    [D,F3,F4] = GenerateDisturbances( ...
        t,Ts,disturbanceType,seed);

    % Generate measurement noise once per Monte Carlo trial
    rng(baseSeed + 10000 + run);
    
    V = zeros(2,N);
    
    % At zero masses, the noise-free sensor output is zero
    for k = 1:N
        V(:,k) = FourTankSystemSensorNoise( ...
            zeros(4,1),p,sigmaMeasurement);
    end


    for c = 1:nControllers

        controllerType = controllerTypes{c};

        switch controllerType
            case 'P'
                Ti = [Inf;Inf];
                Td = [0;0];

            case 'PI'
                Ti = TiPI;
                Td = [0;0];

            case 'PID'
                Ti = TiPID;
                Td = TdPID;
        end

        trial = SimulatePIDTrial( ...
            t,x0,p,us,zReference,D,V, ...
            Kp,Ti,Td,umin,umax,controllerType);

        Zall(:,:,run,c) = trial.Z;
        Uall(:,:,run,c) = trial.U;

        %% Tracking metrics: use true levels, not noisy measurements

        errorZ = trial.Z-zReference;

        RMSE(:,run,c) = sqrt( ...
            mean(errorZ(:,trackingWindow).^2,2));

        Bias(:,run,c) = mean(errorZ(:,finalWindow),2);

        %% Input metrics

        saturationTolerance = 1e-6;

        saturated = ...
            trial.U <= umin+saturationTolerance | ...
            trial.U >= umax-saturationTolerance;

        SaturationPct(:,run,c) = ...
            100*mean(saturated,2);

        % Include the move from nominal flow to the first command
        deltaU = diff([us,trial.U],1,2);

        TotalVariation(:,run,c) = sum(abs(deltaU),2);
    end

    fprintf('Completed trial %d/%d\n',run,nRuns);
end

%% Summary table: one row per controller and tank

Controller = cell(2*nControllers,1);
Tank = zeros(2*nControllers,1);

MeanRMSE = zeros(2*nControllers,1);
StdRMSE = zeros(2*nControllers,1);
MeanBias = zeros(2*nControllers,1);
StdBias = zeros(2*nControllers,1);
MeanSaturationPct = zeros(2*nControllers,1);
MeanTotalVariation = zeros(2*nControllers,1);

row = 0;

for c = 1:nControllers
    for i = 1:2

        row = row+1;

        Controller{row} = controllerTypes{c};
        Tank(row) = i;

        MeanRMSE(row) = mean(RMSE(i,:,c));
        StdRMSE(row) = std(RMSE(i,:,c));

        MeanBias(row) = mean(Bias(i,:,c));
        StdBias(row) = std(Bias(i,:,c));

        MeanSaturationPct(row) = mean(SaturationPct(i,:,c));
        MeanTotalVariation(row) = mean(TotalVariation(i,:,c));
    end
end

Summary = table( ...
    Controller,Tank,MeanRMSE,StdRMSE,MeanBias,StdBias, ...
    MeanSaturationPct,MeanTotalVariation);

disp(Summary);

% RMSE and bias: cm
% Total variation: cm^3/s, accumulated absolute flow changes

%% Plot mean and pointwise 5%-95% trajectory bands

figure('Color','w');

for c = 1:nControllers
    for i = 1:2

        subplot(nControllers,2,(c-1)*2+i);

        % N-by-nRuns matrix
        trajectories = reshape(Zall(i,:,:,c),N,nRuns);

        meanTrajectory = mean(trajectories,2);

        % Empirical quantiles without an additional toolbox
        sortedTrajectories = sort(trajectories,2);

        lowerIndex = max(1,ceil(0.05*nRuns));
        upperIndex = min(nRuns,ceil(0.95*nRuns));

        lowerBand = sortedTrajectories(:,lowerIndex);
        upperBand = sortedTrajectories(:,upperIndex);

        fill([t/60;flipud(t/60)], ...
             [lowerBand;flipud(upperBand)], ...
             [0.8,0.87,1], ...
             'EdgeColor','none', ...
             'FaceAlpha',0.6);
        hold on;

        plot(t/60,meanTrajectory,'b','LineWidth',1.4);
        plot(t/60,zReference(i,:),'k--','LineWidth',1.2);

        title(sprintf('%s: tank %d',controllerTypes{c},i));
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]',i));
        grid on;

        if c == 1 && i == 1
            legend('Empirical 5%-95% band','Mean','Reference', ...
                   'Location','best');
        end
    end
end

sgtitle('Monte Carlo comparison: P, PI and PID');

%% Plot pump flows for the first trial

figure('Color','w');

for i = 1:2
    subplot(2,1,i);
    hold on;

    for c = 1:nControllers
        stairs(t(1:end-1)/60,Uall(i,:,1,c),'LineWidth',1.1);
    end

    xlabel('Time [min]');
    ylabel(sprintf('F_%d [cm^3/s]',i));
    legend(controllerTypes,'Location','best');
    grid on;
end

sgtitle('Applied pump flows: first Monte Carlo trial');

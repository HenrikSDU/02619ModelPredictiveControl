clear;
clc;
close all;

%% Project paths

projectFolder = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectFolder,'src')));

% CasADi must already be on the MATLAB path

%% Parameters and equilibrium

p = FourTankStandardParams();
[us,d] = FourTankOperatingInputs();

[xss,residual,exitflag] = fsolve( ...
    @(x) ModifiedFourTankSystemWrap(x,us,p,d), ...
    [12000;9000;5000;2500], ...
    optimoptions('fsolve','Display','off'));

assert(exitflag > 0 && norm(residual,inf) < 1e-6 ...
       && all(xss > 0), ...
       'A physical equilibrium was not found.');

zss = FourTankSystemOutput(xss,p);

%% Common NMPC settings

Ts = 5;
Npred = 20;

Wz  = eye(2);
Wdu = sqrt(1e-3)*eye(2);

umin = [0;0];
umax = [1000;1000];

zReference = zss + [2;1];
R = repmat(zReference,1,Npred);

%% Build CasADi controller once

nSubsteps = 5;

model = BuildFourTankCasadi(p);
F = BuildFourTankDiscreteCasadi(model,Ts,nSubsteps);

mpcSingle = DesignNMPCCasadi( ...
    model,F,Npred,Wz,Wdu,umin,umax);

mpcMultiple = DesignNMPCMultipleShooting( ...
    model,F,Npred,Wz,Wdu,umin,umax);

%% Common simulation settings

simulationTime = 2*60;

t = (0:Ts:simulationTime)';
N = numel(t);

optionsODE = odeset('RelTol',1e-8,'AbsTol',1e-8);

controllerNames = {'fmincon','Single','Multiple'};
results = struct();

%% Run both closed-loop simulations

for c = 1:numel(controllerNames)

    name = controllerNames{c};

    X = zeros(4,N);
    Z = zeros(2,N);
    U = zeros(2,N-1);

    solveTime = zeros(N-1,1);
    optimalCost = zeros(N-1,1);
    solverStatus = cell(N-1,1);

    X(:,1) = xss;
    Z(:,1) = zss;

    uPrevious = us;
    Uinit = repmat(us,1,Npred);

    firstPrediction = [];

    fprintf('\n--- %s ---\n',name);

    for k = 1:N-1

        xCurrent = X(:,k);

        % Optimize

        % Same timing scope: complete controller function call
        timer = tic;

        switch name

            case 'fmincon'

                [uk,Uoptimal,Zpred,info] = ComputeNMPC( ...
                    xCurrent,d,p,Ts,R,uPrevious, ...
                    Wz,Wdu,umin,umax,Uinit);

                status = sprintf('exitflag %d',info.exitflag);

            case 'Single'
        
                [uk,Uoptimal,Zpred,info] = ComputeNMPCCasadi( ...
                    mpcSingle,xCurrent,d,R,uPrevious,Uinit);

                status = info.status;
        
            case 'Multiple'
        
                [uk,Uoptimal,Zpred,info] = ComputeNMPCMultipleShooting( ...
                    mpcMultiple,xCurrent,d,R,uPrevious,Uinit);

                status = info.status;
        
        end

        solveTime(k) = toc(timer);

        if ~info.success
            error('%s failed at step %d: %s',name,k,status);
        end

        % Check pump bounds

        lowerBounds = repmat(umin,1,Npred);
        upperBounds = repmat(umax,1,Npred);
        tolerance = 1e-5;

        if any(~isfinite(Uoptimal(:))) || ...
           any(Uoptimal(:) < lowerBounds(:)-tolerance) || ...
           any(Uoptimal(:) > upperBounds(:)+tolerance)

            error('Invalid pump commands: %s, step %d.',name,k);
        end

        % Store optimization results

        U(:,k) = uk;
        optimalCost(k) = info.cost;
        solverStatus{k} = status;

        if k == 1
            firstPrediction = Zpred;
        end

        % Nonlinear plant: identical model and integration settings

        [~,Xinterval] = ode15s( ...
            @(time,state) ModifiedFourTankSystem( ...
                time,state,uk,p,d), ...
            [t(k),t(k+1)],xCurrent,optionsODE);

        X(:,k+1) = Xinterval(end,:)';
        Z(:,k+1) = FourTankSystemOutput(X(:,k+1),p);

        % Initialize the next optimization

        uPrevious = uk;
        Uinit = [Uoptimal(:,2:end),Uoptimal(:,end)];

        fprintf( ...
            '%s | %d/%d | cost %.4f | time %.3f s | %s\n', ...
            name,k,N-1,info.cost,solveTime(k),status);

    end

    % Save this controller's results

    results.(name).X = X;
    results.(name).Z = Z;
    results.(name).U = U;

    results.(name).solveTime = solveTime;
    results.(name).optimalCost = optimalCost;
    results.(name).solverStatus = solverStatus;
    results.(name).firstPrediction = firstPrediction;

end

%% Numerical comparison

Controller = controllerNames';
nController = numel(controllerNames);

RMSE_h1 = zeros(nController,1);
RMSE_h2 = zeros(nController,1);
FinalError_h1 = zeros(nController,1);
FinalError_h2 = zeros(nController,1);

FirstTime_s = zeros(nController,1);
MeanTime_s = zeros(nController,1);
MaxTime_s = zeros(nController,1);
DeadlineMisses = zeros(nController,1);

for c = 1:nController

    res = results.(controllerNames{c});

    errorZ = res.Z-zReference;
    rmse = sqrt(mean(errorZ.^2,2));

    RMSE_h1(c) = rmse(1);
    RMSE_h2(c) = rmse(2);

    FinalError_h1(c) = errorZ(1,end);
    FinalError_h2(c) = errorZ(2,end);

    FirstTime_s(c) = res.solveTime(1);
    MeanTime_s(c) = mean(res.solveTime);
    MaxTime_s(c) = max(res.solveTime);
    DeadlineMisses(c) = sum(res.solveTime > Ts);

end

TrackingComparison = table( ...
    Controller,RMSE_h1,RMSE_h2,FinalError_h1,FinalError_h2);

TimingComparison = table( ...
    Controller,FirstTime_s,MeanTime_s,MaxTime_s,DeadlineMisses);

disp('Tracking comparison: errors in cm');
disp(TrackingComparison);

disp('Controller computation times:');
disp(TimingComparison);

fprintf('Maximum level difference between controllers: %.3e cm\n', ...
    max(abs(results.Single.Z(:)-results.Multiple.Z(:))));

fprintf('Maximum command difference between controllers: %.3e cm^3/s\n', ...
    max(abs(results.Single.U(:)-results.Multiple.U(:))));

%% Common plot settings

plotLabels = {'fmincon','CasADi single','CasADi multiple'};
lineStyles = {'-','--',':'};
colors = lines(numel(controllerNames));

%% Closed-loop levels and commands

figure('Color','w');

for i = 1:2

    % Controlled levels
    subplot(2,2,i);
    hold on;

    for c = 1:numel(controllerNames)

        res = results.(controllerNames{c});

        plot(t/60,res.Z(i,:), ...
            'LineStyle',lineStyles{c}, ...
            'Color',colors(c,:), ...
            'LineWidth',1.5, ...
            'DisplayName',plotLabels{c});

    end

    yline(zReference(i),'k--', ...
        'LineWidth',1.2,'DisplayName','Reference');

    xlabel('Time [min]');
    ylabel(sprintf('h_%d [cm]',i));
    legend('Location','best');
    grid on;
    xlim([0,t(end)/60]);

    % Applied pump flows
    subplot(2,2,2+i);
    hold on;

    for c = 1:numel(controllerNames)

        res = results.(controllerNames{c});

        stairs(t/60,[res.U(i,:),res.U(i,end)], ...
            'LineStyle',lineStyles{c}, ...
            'Color',colors(c,:), ...
            'LineWidth',1.5, ...
            'DisplayName',plotLabels{c});

    end

    yline(us(i),'k:', ...
        'LineWidth',1.2,'DisplayName','Nominal flow');

    xlabel('Time [min]');
    ylabel(sprintf('F_%d [cm^3/s]',i));
    legend('Location','best');
    grid on;
    xlim([0,t(end)/60]);

end

sgtitle('NMPC comparison: nonlinear plant and known states');

%% Computation times and optimal costs

figure('Color','w');

subplot(2,1,1);
hold on;

for c = 1:numel(controllerNames)

    res = results.(controllerNames{c});

    plot(t(1:end-1)/60,res.solveTime, ...
        'LineStyle',lineStyles{c}, ...
        'Color',colors(c,:), ...
        'Marker','o', ...
        'MarkerSize',3, ...
        'LineWidth',1.2, ...
        'DisplayName',plotLabels{c});

end

yline(Ts,'r--','LineWidth',1.2, ...
    'DisplayName','Sampling interval');

xlabel('Time [min]');
ylabel('Controller time [s]');
legend('Location','best');
grid on;

subplot(2,1,2);
hold on;

for c = 1:numel(controllerNames)

    res = results.(controllerNames{c});

    plot(t(1:end-1)/60,res.optimalCost, ...
        'LineStyle',lineStyles{c}, ...
        'Color',colors(c,:), ...
        'LineWidth',1.5, ...
        'DisplayName',plotLabels{c});

end

xlabel('Time [min]');
ylabel('Optimal cost');
legend('Location','best');
grid on;

sgtitle('NMPC computation and objective comparison');

%% First optimal predictions

tPrediction = (1:Npred)*Ts;

figure('Color','w');

for i = 1:2

    subplot(2,1,i);
    hold on;

    for c = 1:numel(controllerNames)

        res = results.(controllerNames{c});

        plot(tPrediction/60,res.firstPrediction(i,:), ...
            'LineStyle',lineStyles{c}, ...
            'Color',colors(c,:), ...
            'LineWidth',1.5, ...
            'DisplayName',plotLabels{c});

    end

    yline(zReference(i),'k--', ...
        'LineWidth',1.2,'DisplayName','Reference');

    xlabel('Time [min]');
    ylabel(sprintf('h_%d [cm]',i));
    legend('Location','best');
    grid on;
    xlim([0,Npred*Ts/60]);

end

sgtitle('Predictions computed at the initial instant');

%% Differences: multiple shooting minus single shooting

deltaZ = results.Multiple.Z-results.Single.Z;
deltaU = results.Multiple.U-results.Single.U;

figure('Color','w');

for i = 1:2

    subplot(2,2,i);

    plot(t/60,deltaZ(i,:),'LineWidth',1.4);

    xlabel('Time [min]');
    ylabel(sprintf('\\Delta h_%d [cm]',i));
    grid on;

    subplot(2,2,2+i);

    stairs(t/60,[deltaU(i,:),deltaU(i,end)], ...
        'LineWidth',1.4);

    xlabel('Time [min]');
    ylabel(sprintf('\\Delta F_%d [cm^3/s]',i));
    grid on;

end

sgtitle('Multiple shooting minus single shooting');
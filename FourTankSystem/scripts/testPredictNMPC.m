clear;
clc;
close all;

%% Model and nominal equilibrium

p = FourTankStandardParams();
[us,d] = FourTankOperatingInputs();

xGuess = [12000;9000;5000;2500];

[xss,residual,exitflag] = fsolve( ...
    @(x) ModifiedFourTankSystemWrap(x,us,p,d), ...
    xGuess,optimoptions('fsolve','Display','off'));

zss = FourTankSystemOutput(xss,p);

%% Constant nominal commands

Ts = 5;
Npred = 10;

U = repmat(us,1,Npred);
%U(1,:) = 1.10*us(1);

[Xpred,Zpred] = PredictNMPC(xss,U,d,p,Ts);

%% Check equilibrium preservation

levelDifference = Zpred - zss;

fprintf('Maximum level deviation at equilibrium: %.3e cm\n', max(abs(levelDifference(:))));

tPred = (1:Npred)*Ts;

figure('Color','w');

for i = 1:2
    subplot(2,1,i);

    plot(tPred/60,Zpred(i,:),'LineWidth',1.4);
    hold on;
    yline(zss(i),'k--');

    xlabel('Time [min]');
    ylabel(sprintf('h_%d [cm]',i));
    legend('Prediction','Equilibrium','Location','best');
    grid on;
end

%% Test the cost function

Ts = 5;
Npred = 60;

Wz = eye(2);
Wdu = sqrt(1e-3)*eye(2);

% Start at equilibrium; request the equilibrium levels
R = repmat(zss,1,Npred);
uPrevious = us;

% Candidate 1: keep nominal pump flows
Uconstant = repmat(us,1,Npred);

Jconstant = NMPCCost( ...
    Uconstant,xss,d,p,Ts,R,uPrevious,Wz,Wdu);

% Candidate 2: increase F1 by 10%
Ustep = Uconstant;
Ustep(1,:) = 1.10*us(1);

Jstep = NMPCCost( ...
    Ustep,xss,d,p,Ts,R,uPrevious,Wz,Wdu);

fprintf('Cost with nominal inputs: %.6g\n',Jconstant);
fprintf('Cost with a 10%% step in F1: %.6g\n',Jstep);

%% Optimize one command sequence

Ts = 5;

% Short horizon for the first computational test
Npred = 20;

zReference = zss + [2;1];
R = repmat(zReference,1,Npred);

Wz = eye(2);
Wdu = sqrt(1e-3)*eye(2);

umin = [0;0];
umax = [1000;1000];

uPrevious = us;
Uinit = repmat(us,1,Npred);

% Cost of keeping the nominal flows
Jinitial = NMPCCost( ...
    Uinit,xss,d,p,Ts,R,uPrevious,Wz,Wdu);

% Optimize
tic;

[u,Uoptimal,Zpred,info] = ComputeNMPC( ...
    xss,d,p,Ts,R,uPrevious,Wz,Wdu,umin,umax,Uinit);

elapsed = toc;

fprintf('Initial cost: %.6g\n',Jinitial);
fprintf('Optimized cost: %.6g\n',info.cost);
fprintf('Optimization time: %.2f s\n',elapsed);

disp('First pump commands [cm^3/s]:');
disp(u);


%% Plot the optimal predicted trajectory

tPred = (1:Npred)*Ts;
tInputs = (0:Npred-1)*Ts;

figure('Color','w');

for i = 1:2
    subplot(2,2,i);

    plot(tPred/60,Zpred(i,:),'LineWidth',1.4);
    hold on;
    yline(zReference(i),'k--');

    xlabel('Time [min]');
    ylabel(sprintf('h_%d [cm]',i));
    legend('Optimal prediction','Reference','Location','best');
    grid on;

    subplot(2,2,2+i);

    stairs(tInputs/60,Uoptimal(i,:),'LineWidth',1.4);
    hold on;
    yline(us(i),'k:');

    xlabel('Time [min]');
    ylabel(sprintf('F_%d [cm^3/s]',i));
    legend('Optimal flow','Nominal flow','Location','best');
    grid on;
end
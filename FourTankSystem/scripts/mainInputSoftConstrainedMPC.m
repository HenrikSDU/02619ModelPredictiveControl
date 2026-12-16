clear;
clc;
close all;

modelDir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'data');
data = load(fullfile(modelDir,'linearModel.mat'));
identified = load(fullfile(modelDir,'identifiedModel.mat'));

assert(norm(identified.us - data.us) < 1e-9, ...
       'The two models use different pump operating points.');

Ts = data.Ts;
sysIdDisc = ss(c2d(identified.Gidentified,Ts,'zoh'));
[Aid,Bid,Cid,Did] = ssdata(sysIdDisc);
assert(norm(Did,'fro') < 1e-10, ...
       'The MPC prediction assumes no direct input-to-output term.');

models(1) = struct('name','Problem 5 linearized model', ...
                   'A',data.Adisc,'B',data.Bdisc,'C',data.Cdisc);
models(2) = struct('name','Problem 4 identified model', ...
                   'A',Aid,'B',Bid,'C',Cid);

Npred = 60;
nu = numel(data.us);
nz = numel(data.yss);
Wz = eye(nz);
Wu = sqrt(1e-3)*eye(nu);
Wdu = sqrt(1e-3)*eye(nu);

% Example limits for comparing the constrained controllers.
uMin = data.us - [20;20];
uMax = data.us + [20;20];
duMin = -[5;5];
duMax = [5;5];
zMin = data.yss + [0.5;0.3];
zMax = data.yss + [2.5;1.7];
softWeight = 100;

zSetpoint = data.yss + [3;2];
r = zSetpoint - data.yss;
ubar = zeros(nu,1);

t = (0:Ts:5*60)';
Nt = numel(t);
tPrediction = (1:Npred)*Ts;

for modelIndex = 1:numel(models)
    model = models(modelIndex);
    nx = size(model.A,1);
    mpc = DesignInputSoftConstrainedMPC( ...
        model.A,model.B,model.C,Npred,Wz,Wu,Wdu, ...
        data.us,uMin,uMax,data.yss,zMin,zMax,softWeight,duMin,duMax);

    % The simulated state is supplied directly to the controller.
    X = zeros(nx,Nt);
    U = zeros(nu,Nt-1);
    E = zeros(nz,Nt-1);
    uPrevious = zeros(nu,1);
    previousPlan = [];

    for k = 1:Nt-1
        [uk,Uk,Zk,Ek] = ComputeInputSoftConstrainedMPC( ...
            mpc,X(:,k),r,ubar,uPrevious,previousPlan);

        if k == 1
            firstPrediction = reshape(Zk,nz,Npred);
            firstSlack = reshape(Ek,nz,Npred);
        end

        U(:,k) = uk;
        E(:,k) = Ek(1:nz);
        X(:,k+1) = model.A*X(:,k) + model.B*uk;
        uPrevious = uk;
        previousPlan = Uk;
    end

    Zabsolute = data.yss + model.C*X;
    Uabsolute = data.us + U;
    moves = [U(:,1),diff(U,1,2)];

    lower = repmat(uMin,1,Nt-1);
    upper = repmat(uMax,1,Nt-1);
    moveLower = repmat(duMin,1,Nt-1);
    moveUpper = repmat(duMax,1,Nt-1);
    outputLower = repmat(zMin,1,Nt-1);
    outputUpper = repmat(zMax,1,Nt-1);
    tol = 1e-6;
    assert(all(Uabsolute(:) >= lower(:)-tol) && ...
           all(Uabsolute(:) <= upper(:)+tol), ...
           'Applied pump flow exceeds an input bound.');
    assert(all(moves(:) >= moveLower(:)-tol) && ...
           all(moves(:) <= moveUpper(:)+tol), ...
           'Applied pump change exceeds a move bound.');
    nextLevels = Zabsolute(:,2:end);
    assert(all(E(:) >= -tol) && ...
           all(nextLevels(:) + E(:) >= outputLower(:)-tol) && ...
           all(nextLevels(:) - E(:) <= outputUpper(:)+tol), ...
           'The output slack does not cover the soft-bound violation.');

    fprintf('\n%s\n',model.name);
    fprintf('First pump flow: [%.2f, %.2f] cm^3/s\n',data.us+U(:,1));
    fprintf('Final levels:    [%.2f, %.2f] cm\n',Zabsolute(:,end));
    fprintf('Peak slack:      [%.3f, %.3f] cm\n',max(E,[],2));

    figure('Color','w');
    for i = 1:nz
        subplot(3,2,i);
        plot(t/60,Zabsolute(i,:),'LineWidth',1.5);
        hold on;
        yline(zMin(i),'r--');
        yline(zMax(i),'r--');
        yline(zSetpoint(i),'k:');
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]',i));
        legend('Level','Soft lower','Soft upper','Setpoint', ...
               'Location','best');
        grid on;
    end
    for i = 1:nu
        subplot(3,2,2+i);
        stairs(t(1:end-1)/60,Uabsolute(i,:),'LineWidth',1.5);
        hold on;
        yline(uMin(i),'r--');
        yline(uMax(i),'r--');
        yline(data.us(i),'k:');
        xlabel('Time [min]');
        ylabel(sprintf('F_%d [cm^3/s]',i));
        legend('Applied flow','Hard lower','Hard upper','Nominal flow', ...
               'Location','best');
        grid on;
    end
    for i = 1:nz
        subplot(3,2,4+i);
        stairs(t(2:end)/60,E(i,:),'LineWidth',1.5);
        xlabel('Time [min]');
        ylabel(sprintf('Slack %d [cm]',i));
        grid on;
    end
    sgtitle(sprintf('Input and soft-output constrained MPC: %s',model.name));

    figure('Color','w');
    for i = 1:nz
        subplot(nz,1,i);
        plot(tPrediction/60,data.yss(i)+firstPrediction(i,:), ...
             '--','LineWidth',1.5);
        hold on;
        plot(t/60,Zabsolute(i,:),'LineWidth',1.3);
        yline(zMin(i),'r--');
        yline(zMax(i),'r--');
        yline(zSetpoint(i),'k:');
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]',i));
        legend('Initial prediction','Closed-loop response', ...
               'Soft lower','Soft upper','Setpoint','Location','best');
        xlim([0 Npred*Ts/60]);
        grid on;
    end
    sgtitle(sprintf('First prediction: %s (peak slack %.2f cm)', ...
                    model.name,max(firstSlack(:))));
end

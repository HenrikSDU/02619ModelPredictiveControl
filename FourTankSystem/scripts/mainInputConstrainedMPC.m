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

% Example limits chosen to make the constrained response visible.
uMin = data.us - [20;20];
uMax = data.us + [20;20];
duMin = -[5;5];
duMax = [5;5];

zSetpoint = data.yss + [3;2];
r = zSetpoint - data.yss;
ubar = zeros(nu,1);

t = (0:Ts:5*60)';
Nt = numel(t);
tPrediction = (1:Npred)*Ts;

for modelIndex = 1:numel(models)
    model = models(modelIndex);
    nx = size(model.A,1);
    mpc = DesignInputConstrainedMPC( ...
        model.A,model.B,model.C,Npred,Wz,Wu,Wdu, ...
        data.us,uMin,uMax,duMin,duMax);

    % The simulation supplies the model state directly to the controller.
    X = zeros(nx,Nt);
    U = zeros(nu,Nt-1);
    uPrevious = zeros(nu,1);
    previousPlan = [];

    [uFree,~,~] = ComputeUnconstrainedMPC( ...
        mpc,X(:,1),r,ubar,uPrevious);

    for k = 1:Nt-1
        [uk,Uk,Zk] = ComputeInputConstrainedMPC( ...
            mpc,X(:,k),r,ubar,uPrevious,previousPlan);

        if k == 1
            firstCommand = uk;
            firstPrediction = reshape(Zk,nz,Npred);
        end

        U(:,k) = uk;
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
    tol = 1e-6;
    assert(all(Uabsolute(:) >= lower(:)-tol) && ...
           all(Uabsolute(:) <= upper(:)+tol), ...
           'Applied pump flow exceeds an input bound.');
    assert(all(moves(:) >= moveLower(:)-tol) && ...
           all(moves(:) <= moveUpper(:)+tol), ...
           'Applied pump change exceeds a move bound.');

    fprintf('\n%s\n',model.name);
    fprintf('First unconstrained flow: [%.2f, %.2f] cm^3/s\n', ...
            data.us + uFree);
    fprintf('First constrained flow:   [%.2f, %.2f] cm^3/s\n', ...
            data.us + firstCommand);
    fprintf('Final levels:             [%.2f, %.2f] cm\n', ...
            Zabsolute(:,end));

    figure('Color','w');
    for i = 1:nz
        subplot(2,2,i);
        plot(t/60,Zabsolute(i,:),'LineWidth',1.5);
        hold on;
        yline(zSetpoint(i),'k--');
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]',i));
        legend('Level','Setpoint','Location','best');
        grid on;
    end
    for i = 1:nu
        subplot(2,2,nz+i);
        stairs(t(1:end-1)/60,Uabsolute(i,:),'LineWidth',1.5);
        hold on;
        yline(uMin(i),'r--');
        yline(uMax(i),'r--');
        yline(data.us(i),'k:');
        xlabel('Time [min]');
        ylabel(sprintf('F_%d [cm^3/s]',i));
        legend('Applied flow','Lower bound','Upper bound','Nominal flow', ...
               'Location','best');
        grid on;
    end
    sgtitle(sprintf('Input-constrained MPC: %s',model.name));

    figure('Color','w');
    for i = 1:nz
        subplot(nz,1,i);
        plot(tPrediction/60,data.yss(i)+firstPrediction(i,:), ...
             '--','LineWidth',1.5);
        hold on;
        plot(t/60,Zabsolute(i,:),'LineWidth',1.3);
        yline(zSetpoint(i),'k:');
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]',i));
        legend('Initial prediction','Closed-loop response','Setpoint', ...
               'Location','best');
        xlim([0 Npred*Ts/60]);
        grid on;
    end
    sgtitle(sprintf('First prediction: %s',model.name));
end

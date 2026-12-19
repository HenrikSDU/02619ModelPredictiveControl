clear;
clc;
close all;

modelDir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'data');
data = load(fullfile(modelDir,'linearModel.mat'));
identified = load(fullfile(modelDir,'identifiedModel.mat'));

assert(norm(identified.us - data.us) < 1e-9, ...
       'The two models use different pump operating points.');

Ts = data.Ts;
sysIdDisc = minreal(ss(c2d(identified.Gidentified,Ts,'zoh')));
[Aid,Bid,Cid,Did] = ssdata(sysIdDisc);
assert(norm(Did,'fro') < 1e-10, ...
       'The MPC prediction assumes no direct input-to-output term.');

models(1) = struct('name','Problem 5 linearized model', ...
                   'A',data.Adisc,'B',data.Bdisc,'C',data.Cdisc);
models(2) = struct('name','Problem 4 identified model', ...
                   'A',Aid,'B',Bid,'C',Cid);

Npred = 60;
nu = numel(data.us);
ny = numel(data.yss);

% Hard pump limits, move bounds, and soft minimum tank levels.
uMin = data.us - [20;20];
uMax = data.us + [20;20];
duMin = -[1;1];
duMax = [1;1];

yRefMin = data.yss + [1.5;1.0];
r = yRefMin - data.yss;
rho = [100;100];

minutes = 5;
t = (0:Ts:minutes*60)';
Nt = numel(t);
tExt = (0:Ts:(minutes*60 + Npred*Ts))';
tPrediction = (1:Npred)*Ts;

% Time-varying pumping unit costs c(t) for Pump 1 and Pump 2.
cProfile = [0.25 + 0.15*sin(3*2*pi*tExt/(5*60)), ...
            0.35 - 0.25*sin(3*2*pi*tExt/(5*60))]';

for modelIndex = 1:numel(models)
    model = models(modelIndex);
    nx = size(model.A,1);
    mpc = DesignSoftEconomicMPC( ...
        model.A,model.B,model.C,Npred,rho, ...
        data.us,uMin,uMax,data.yss,[],duMin,duMax);

    % The simulation supplies the model state directly to the controller.
    X = zeros(nx,Nt);
    U = zeros(nu,Nt-1);
    V = zeros(ny,Nt-1);
    uPrevious = zeros(nu,1);

    for k = 1:Nt-1
        cHorizon = reshape(cProfile(:,k:k+Npred-1),[],1);
        [uk,~,Yk,Vk] = ComputeSoftEconomicMPC( ...
            mpc,X(:,k),r,cHorizon,uPrevious);

        if k == 1
            firstCommand = uk;
            firstPrediction = reshape(Yk,ny,Npred);
            firstSlack = reshape(Vk,ny,Npred);
        end

        U(:,k) = uk;
        V(:,k) = Vk(1:ny);
        X(:,k+1) = model.A*X(:,k) + model.B*uk;
        uPrevious = uk;
    end

    Yabsolute = data.yss + model.C*X;
    Uabsolute = data.us + U;
    moves = [U(:,1),diff(U,1,2)];

    cRealized = cProfile(:,1:Nt-1);
    totalPumpingCost = sum(sum(cRealized.*Uabsolute,1))*Ts;

    lower = repmat(uMin,1,Nt-1);
    upper = repmat(uMax,1,Nt-1);
    moveLower = repmat(duMin,1,Nt-1);
    moveUpper = repmat(duMax,1,Nt-1);
    refLower = repmat(yRefMin,1,Nt-1);
    tol = 1e-6;
    assert(all(Uabsolute(:) >= lower(:)-tol) && ...
       all(Uabsolute(:) <= upper(:)+tol), ...
       'Applied pump flow exceeds an input bound.');

    assert(all(moves(:) >= moveLower(:)-tol) && ...
           all(moves(:) <= moveUpper(:)+tol), ...
           'Applied pump change exceeds a move bound.');
    nextLevels = Yabsolute(:,2:end);
    assert(all(V(:) >= -tol) && ...
           all(nextLevels(:) + V(:) >= refLower(:)-tol), ...
           'The output slack does not cover the minimum-level violation.');

    fprintf('\n%s\n',model.name);
    fprintf('First pump flow:    [%.2f, %.2f] cm^3/s\n', ...
            data.us + firstCommand);
    fprintf('Final levels:       [%.2f, %.2f] cm\n', ...
            Yabsolute(:,end));
    fprintf('Peak slack:         [%.3f, %.3f] cm\n',max(V,[],2));
    fprintf('Total pumping cost: %.2f\n',totalPumpingCost);

    figure('Color','w');
    for i = 1:ny
        subplot(4,2,i);
        plot(t/60,Yabsolute(i,:),'LineWidth',1.5);
        hold on;
        yline(yRefMin(i),'r--');
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]',i));
        legend('Level','Minimum reference','Location','best');
        grid on;
    end
    for i = 1:nu
        subplot(4,2,ny+i);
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
    for i = 1:ny
        subplot(4,2,2*ny+i);
        stairs(t(2:end)/60,V(i,:),'LineWidth',1.5);
        xlabel('Time [min]');
        ylabel(sprintf('Slack v_%d [cm]',i));
        grid on;
    end
    for i = 1:nu
        subplot(4,2,3*ny+i);
        plot(t(1:end-1)/60,cRealized(i,:),'m','LineWidth',1.5);
        xlabel('Time [min]');
        ylabel(sprintf('Cost c_%d',i));
        grid on;
    end
    sgtitle(sprintf('Soft Economic MPC: %s',model.name));

    figure('Color','w');
    for i = 1:ny
        subplot(ny,1,i);
        plot(tPrediction/60,data.yss(i)+firstPrediction(i,:), ...
             '--','LineWidth',1.5);
        hold on;
        plot(t/60,Yabsolute(i,:),'LineWidth',1.3);
        yline(yRefMin(i),'r--');
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]',i));
        legend('Initial prediction','Closed-loop response', ...
               'Minimum reference','Location','best');
        xlim([0 Npred*Ts/60]);
        grid on;
    end
    sgtitle(sprintf('First prediction: %s (peak slack %.2f cm)', ...
                    model.name,max(firstSlack(:))));
end

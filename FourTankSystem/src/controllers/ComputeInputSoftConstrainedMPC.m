function [u,Uk,Zk,Ek,info] = ComputeInputSoftConstrainedMPC( ...
    mpc,x,r,ubar,uPrevious,previousPlan,w)
    % Solve the MPC QP and return the input, output, and slack predictions.

    if nargin < 6
        previousPlan = [];
    end
    if nargin < 7
        w = [];
    end

    nu = mpc.nu;
    nSlack = mpc.N*mpc.nz;
    uPrevious = uPrevious(:);
    assert(numel(uPrevious) == nu, 'uPrevious must match the input size.');

    rVec = r(:);
    nz   = size(mpc.Phi_x, 1) / mpc.N;
    if numel(rVec) == nz
        Rk = repmat(rVec, mpc.N, 1);
    else
        Rk = rVec;
    end

    Ubar = repmat(ubar(:),mpc.N,1);

    % Free response
    bk = mpc.Phi_x*x(:);
    if isfield(mpc, 'Phi_w') && ~isempty(mpc.Phi_w) && ~isempty(w)
        bk = bk + mpc.Phi_w*w(:);
    end

    gInput = mpc.Mz*(Rk - bk) + mpc.Mu*Ubar + mpc.Mdu*uPrevious;
    g = [gInput; zeros(nSlack,1)];

    if isempty(previousPlan)
        inputInit = repmat(uPrevious,mpc.N,1);
    else
        previousPlan = previousPlan(:);
        assert(numel(previousPlan) == mpc.N*nu, ...
               'previousPlan has the wrong length.');
        inputInit = [previousPlan(nu+1:end); previousPlan(end-nu+1:end)];
    end

    predictedInit = bk + mpc.Gamma*inputInit;
    slackInit = max([zeros(nSlack,1), ...
                     mpc.softLower - predictedInit, ...
                     predictedInit - mpc.softUpper],[],2);
    xinit = [inputInit; slackInit];

    outputLower = [mpc.softLower - bk; -inf(nSlack,1)];
    outputUpper = [inf(nSlack,1); mpc.softUpper - bk];
    if isempty(mpc.Lambda)
        bl = outputLower;
        bu = outputUpper;
    else
        bl = [mpc.moveLower + mpc.I0*uPrevious; outputLower];
        bu = [mpc.moveUpper + mpc.I0*uPrevious; outputUpper];
    end

    [solution,info] = qpsolver( ...
        mpc.Hqp,g,mpc.lowerQP,mpc.upperQP,mpc.Aqp,bl,bu,xinit);
    if ~info.success
        error('Soft-constrained MPC QP failed (exitflag %d).',info.exitflag);
    end

    Uk = solution(1:mpc.N*nu);
    Ek = solution(mpc.N*nu+1:end);
    u = Uk(1:nu);
    Zk = bk + mpc.Gamma*Uk;
end

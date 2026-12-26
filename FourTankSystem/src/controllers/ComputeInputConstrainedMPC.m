function [u,Uk,Zk,info] = ComputeInputConstrainedMPC(mpc,x,r,ubar,uPrevious,previousPlan,w)
% Compute a constrained input plan and return its first command.

    if nargin < 6
        previousPlan = [];
    end
    if nargin < 7
        w = [];
    end

    nu = mpc.nu;
    uPrevious = uPrevious(:);
    assert(numel(uPrevious) == nu, 'uPrevious must have one entry per input.');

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

    g = mpc.Mz*(Rk - bk) + mpc.Mu*Ubar + mpc.Mdu*uPrevious;

    if isempty(previousPlan)
        xinit = repmat(uPrevious,mpc.N,1); 
    else
        previousPlan = previousPlan(:);
        assert(numel(previousPlan) == mpc.N*nu, ...
               'previousPlan has the wrong length.');
        xinit = [previousPlan(nu+1:end); previousPlan(end-nu+1:end)];
    end

    if isempty(mpc.Lambda)
        bl = [];
        bu = [];
    else
        bl = mpc.moveLower + mpc.I0*uPrevious;
        bu = mpc.moveUpper + mpc.I0*uPrevious;
    end

    [Uk,info] = qpsolver(mpc.H,g,mpc.lower,mpc.upper, ...
                         mpc.Lambda,bl,bu,xinit);
    if ~info.success
        error('Input-constrained MPC QP failed (exitflag %d).',info.exitflag);
    end

    u = Uk(1:nu);
    Zk = bk + mpc.Gamma*Uk;
end

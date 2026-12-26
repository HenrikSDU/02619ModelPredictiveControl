function [u,Uk,Zk,info] = ComputeUnconstrainedMPC(mpc,x,r,ubar,uPrevious,w)

    if nargin < 6
        w = [];
    end

    rVec = r(:);
    nz   = size(mpc.Phi_x, 1) / mpc.N;
    if numel(rVec) == nz
        Rk = repmat(rVec, mpc.N, 1);
    else
        Rk = rVec;
    end

    Ubar      = repmat(ubar(:), mpc.N, 1);
    uPrevious = uPrevious(:);

    % Free response
    bk = mpc.Phi_x * x(:);
    if isfield(mpc, 'Phi_w') && ~isempty(mpc.Phi_w) && ~isempty(w)
        bk = bk + mpc.Phi_w * w(:);
    end

    ck = Rk - bk;

    % Linear term
    g = mpc.Mz * ck + mpc.Mu * Ubar + mpc.Mdu * uPrevious;

    % Solve unconstrained QP via qpsolver
    [Uk, info] = qpsolver(mpc.H, g, [], [], [], [], [], []);

    if ~info.success
        warning('ComputeUnconstrainedMPC:QPFailed', ...
            'qpsolver did not converge (exitflag = %d).', info.exitflag);
    end

    % First command and predicted outputs
    u  = Uk(1:mpc.nu);
    Zk = bk + mpc.Gamma * Uk;

end

function [u,Uk,Zk] = ComputeUnconstrainedMPC(mpc,x,r,ubar,uPrevious)

    rVec = r(:);
    nz   = size(mpc.Phi_x, 1) / mpc.N;
    if numel(rVec) == nz
        Rk = repmat(rVec, mpc.N, 1);
    else
        Rk = rVec;
    end

    Ubar = repmat(ubar,mpc.N,1);

    % Free response
    bk = mpc.Phi_x*x;

    ck = Rk - bk;

    % Linear term
    g = mpc.Mz*ck + mpc.Mu*Ubar + mpc.Mdu*uPrevious;

    % Unconstrained optimum: H*Uk + g = 0
    %[Uk,info] = qpsolver(mpc.H,g,[],[],[],[],[],[]);
    Uk = -(mpc.H \ g); 

    % First command and predicted outputs
    u = Uk(1:mpc.nu);
    Zk = bk + mpc.Gamma*Uk;

end
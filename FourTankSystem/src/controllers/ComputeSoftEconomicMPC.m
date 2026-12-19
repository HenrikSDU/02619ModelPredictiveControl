function [u,Uk,Yk,Vk,info] = ComputeSoftEconomicMPC( ...
    mpc,x,r,c,uPrevious,d)

    if nargin < 6
        d = [];
    end

    N = mpc.N;
    nx = mpc.nx;
    nu = mpc.nu;
    ny = mpc.ny;
    nd = mpc.nd;
    nU = N*nu;
    nV = N*ny;

    x = x(:);
    uPrevious = uPrevious(:);
    assert(numel(x) == nx, 'x must match the state size.');
    assert(numel(uPrevious) == nu, 'uPrevious must match the input size.');

    % Stack lower output reference r (deviation from mpc.yss)
    r = r(:);
    if numel(r) == ny
        Rk = repmat(r,N,1);
    else
        assert(numel(r) == nV, 'r must have length ny or N*ny.');
        Rk = r;
    end

    % Stack pumping cost c over the prediction horizon
    c = c(:);
    if numel(c) == nu
        gu = repmat(c,N,1);
    else
        assert(numel(c) == nU, 'c must have length nu or N*nu.');
        gu = c;
    end
    g = [gu; mpc.gv];

    % Stack disturbance sequence d (if the design includes E)
    if nd == 0
        freeResponse = mpc.Phi*x;
    else
        if isempty(d)
            Dk = zeros(N*nd,1);
        else
            d = d(:);
            if numel(d) == nd
                Dk = repmat(d,N,1);
            else
                assert(numel(d) == N*nd, 'd must have length nd or N*nd.');
                Dk = d;
            end
        end
        freeResponse = mpc.Phi*x + mpc.Gamma_d*Dk;
    end

    Rbar = Rk - freeResponse;

    % Assemble right-hand side b for mpc.Alp*[U; V] >= b
    if isempty(mpc.Psi)
        b = [ mpc.lower;
             -mpc.upper;
              zeros(nV,1);
              Rbar];
    else
        bl = mpc.moveLower + mpc.I0*uPrevious;
        bu = mpc.moveUpper + mpc.I0*uPrevious;
        b = [ mpc.lower;
             -mpc.upper;
              zeros(nV,1);
              bl;
             -bu;
              Rbar];
    end

    % Convert Alp*x >= b to (-Alp)*x <= (-b) for MATLAB linprog
    options = optimoptions('linprog', ...
        'Display','off', ...
        'ConstraintTolerance',1e-9, ...
        'OptimalityTolerance',1e-9);
    [solution,fval,exitflag,output,lambda] = linprog( ...
        g,-mpc.Alp,-b,[],[],[],[],options);


    info.success = (exitflag > 0);
    info.exitflag = exitflag;
    info.fval = fval;
    info.output = output;
    info.lambda = lambda;

    if ~info.success
        error('Soft Economic MPC LP failed (exitflag %d).',info.exitflag);
    end

    Uk = solution(1:nU);
    Vk = solution(nU+1:end);
    u = Uk(1:nu);
    Yk = freeResponse + mpc.Gamma_u*Uk;
end

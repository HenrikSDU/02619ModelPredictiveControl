function mpc = DesignSoftEconomicMPC(A,B,Cz,N,rho,us,uMin,uMax,yss,E,duMin,duMax)

    if nargin < 10
        E = [];
    end
    if nargin < 11
        duMin = [];
    end
    if nargin < 12
        duMax = [];
    end

    if isempty(E)
        nd = 0;
    else
        nd = size(E,2);
    end


    nx = size(A,1);
    nu = size(B,2);
    ny = size(Cz,1);

    us = us(:);
    uMin = uMin(:);
    uMax = uMax(:);
    yss = yss(:);
    rho = rho(:);


    % Prediction: Y = Phi*x0 + Gamma_u*U + Gamma_d*D

    Phi = zeros(N*ny,nx);
    Gamma_u = zeros(N*ny,N*nu);
    Gamma_d = zeros(N*ny,N*nd);

    for j = 1:N
        rows = (j-1)*ny + (1:ny);

        Phi(rows,:) = Cz*A^j;

        for i = 1:j
            uCols = (i-1)*nu + (1:nu);
            Gamma_u(rows,uCols) = Cz*A^(j-i)*B;

            if nd > 0
                dCols = (i-1)*nd + (1:nd);
                Gamma_d(rows,dCols) = Cz*A^(j-i)*E;
            end
        end
    end

    % Decision vector x = [U; V] with U in deviations from us

    nU = N*nu;
    nV = N*ny;

    Umin = repmat(uMin - us,N,1);
    Umax = repmat(uMax - us,N,1);
    gv = repmat(rho,N,1);

    % Input differences: Psi*U with bl <= Psi*U <= bu

    if isempty(duMin)
        Psi = [];
        I0 = [];
        moveLower = [];
        moveUpper = [];
    else
        Psi = eye(nU);
        for j = 2:N
            rows = (j-1)*nu + (1:nu);
            cols = (j-2)*nu + (1:nu);
            Psi(rows,cols) = -eye(nu);
        end
        I0 = [eye(nu); zeros((N-1)*nu,nu)];
        moveLower = repmat(duMin,N,1);
        moveUpper = repmat(duMax,N,1);
    end

    % Stacked LP inequality matrix for Alp*x >= b:
    %   U >= Umin,  -U >= -Umax,  V >= 0,
    %   Psi*U >= bl,  -Psi*U >= -bu,  Gamma_u*U + V >= Rbar

    if isempty(Psi)
        Alp = [ eye(nU),  zeros(nU,nV);
               -eye(nU),  zeros(nU,nV);
                zeros(nV,nU), eye(nV);
                Gamma_u,  eye(nV)];
    else
        Alp = [ eye(nU),  zeros(nU,nV);
               -eye(nU),  zeros(nU,nV);
                zeros(nV,nU), eye(nV);
                Psi,      zeros(nU,nV);
               -Psi,      zeros(nU,nV);
                Gamma_u,  eye(nV)];
    end

    % Store the design

    mpc.Phi = Phi;
    mpc.Gamma_u = Gamma_u;
    mpc.Gamma_d = Gamma_d;

    mpc.Psi = Psi;
    mpc.I0 = I0;
    mpc.Alp = Alp;

    mpc.us = us;
    mpc.uMin = uMin;
    mpc.uMax = uMax;
    mpc.yss = yss;
    mpc.rho = rho;
    mpc.gv = gv;

    mpc.lower = Umin;
    mpc.upper = Umax;
    mpc.moveLower = moveLower;
    mpc.moveUpper = moveUpper;

    mpc.N = N;
    mpc.nx = nx;
    mpc.nu = nu;
    mpc.ny = ny;
    mpc.nd = nd;
end

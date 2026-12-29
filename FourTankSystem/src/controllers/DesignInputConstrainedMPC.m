function mpc = DesignInputConstrainedMPC(A,B,Cz,N,Wz,Wu,Wdu,us,uMin,uMax,duMin,duMax,G)
    % Design an MPC with absolute pump bounds and optional move bounds.
    % duMin and duMax are changes in flow per sample, not flow rates per second.

    if nargin < 11
        duMin = [];
    end
    if nargin < 12
        duMax = [];
    end
    if nargin < 13
        G = [];
    end

    nu = size(B,2);
    us = us(:);
    uMin = uMin(:);
    uMax = uMax(:);

    assert(isscalar(N) && N >= 1 && N == fix(N), ...
           'N must be a positive integer.');
    assert(numel(us) == nu && numel(uMin) == nu && numel(uMax) == nu, ...
           'Pump operating points and bounds must have one entry per input.');
    assert(all(isfinite([us; uMin; uMax])) && all(uMin <= us) && all(us <= uMax), ...
           'The nominal pump flows must lie within finite input bounds.');
    assert(isempty(duMin) == isempty(duMax), ...
           'Supply both move bounds, or neither.');

    if ~isempty(duMin)
        duMin = duMin(:);
        duMax = duMax(:);
        assert(numel(duMin) == nu && numel(duMax) == nu && ...
               all(isfinite([duMin; duMax])) && ...
               all(duMin <= 0) && all(duMax >= 0), ...
               'Move bounds must be finite, include zero, and match the input size.');
    end

    mpc = DesignUnconstrainedMPC(A,B,Cz,N,Wz,Wu,Wdu,G);

    % The QP decision vector contains pump deviations from us.
    mpc.us = us;
    mpc.uMin = uMin;
    mpc.uMax = uMax;
    mpc.lower = repmat(uMin - us,N,1);
    mpc.upper = repmat(uMax - us,N,1);

    if isempty(duMin)
        mpc.Lambda = [];
        mpc.I0 = [];
        mpc.moveLower = [];
        mpc.moveUpper = [];
    else
        Lambda = eye(N*nu);
        for j = 2:N
            rows = (j-1)*nu + (1:nu);
            cols = (j-2)*nu + (1:nu);
            Lambda(rows,cols) = -eye(nu);
        end
        mpc.Lambda = Lambda;
        mpc.I0 = [eye(nu); zeros((N-1)*nu,nu)];
        mpc.moveLower = repmat(duMin,N,1);
        mpc.moveUpper = repmat(duMax,N,1);
    end
end

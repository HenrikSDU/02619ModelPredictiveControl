function mpc = DesignInputSoftConstrainedMPC(A,B,Cz,N,Wz,Wu,Wdu, ...
    us,uMin,uMax,zs,zMin,zMax,softWeight,duMin,duMax,G)
    % Design an MPC with hard input bounds and soft output bounds.

    if nargin < 15
        duMin = [];
    end
    if nargin < 16
        duMax = [];
    end
    if nargin < 17
        G = [];
    end

    nz = size(Cz,1);
    zs = zs(:);
    zMin = zMin(:);
    zMax = zMax(:);

    assert(numel(zs) == nz && numel(zMin) == nz && numel(zMax) == nz, ...
           'Output operating points and bounds must match the output size.');
    assert(all(isfinite([zs; zMin; zMax])) && all(zMin <= zMax), ...
           'Output bounds must be finite and ordered.');
    assert(isscalar(softWeight) && isfinite(softWeight) && softWeight > 0, ...
           'softWeight must be positive and finite.');

    mpc = DesignInputConstrainedMPC( ...
        A,B,Cz,N,Wz,Wu,Wdu,us,uMin,uMax,duMin,duMax,G);

    nSlack = N*nz;
    slackIdentity = eye(nSlack);

    mpc.nz = nz;
    mpc.zs = zs;
    mpc.zMin = zMin;
    mpc.zMax = zMax;
    mpc.softLower = repmat(zMin - zs,N,1);
    mpc.softUpper = repmat(zMax - zs,N,1);
    mpc.softWeight = softWeight;

    % The QP decision vector is [pump deviations; output slacks].
    mpc.Hqp = blkdiag(mpc.H,softWeight*slackIdentity);
    mpc.lowerQP = [mpc.lower; zeros(nSlack,1)];
    mpc.upperQP = [mpc.upper; inf(nSlack,1)];

    outputRows = [mpc.Gamma, slackIdentity;
                  mpc.Gamma,-slackIdentity];
    if isempty(mpc.Lambda)
        mpc.Aqp = outputRows;
    else
        mpc.Aqp = [mpc.Lambda, zeros(N*mpc.nu,nSlack);
                   outputRows];
    end
end

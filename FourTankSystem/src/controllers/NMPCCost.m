function J = NMPCCost(U,x0,d,p,Ts,R,uPrevious,Wz,Wdu)
    % U         : 2-by-N candidate absolute pump flows
    % R         : 2-by-N absolute level references
    % uPrevious : 2-by-1 previously applied absolute flows

    % Nonlinear output predictions
    [~,Zpred] = PredictNMPC(x0,U,d,p,Ts);

    % Tracking errors
    errorZ = Zpred - R;

    % Input changes, including the first move
    deltaU = diff([uPrevious, U],1,2);

    % Weighted errors
    weightedZ = Wz * errorZ;
    weightedDu = Wdu * deltaU;

    % Quadratic cost
    J = 0.5 * sum(weightedZ(:).^2) + 0.5 * sum(weightedDu(:).^2);

end
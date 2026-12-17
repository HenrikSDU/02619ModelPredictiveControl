function [Xpred,Zpred] = PredictNMPC(x0,U,d,p,Ts)
    % Nonlinear predictions using absolute quantities.
    %
    % Inputs:
    %   x0 : 4-by-1 initial masses [g]
    %   U  : 2-by-N future pump flows [cm^3/s]
    %   d  : 2-by-1 constant disturbance flows [cm^3/s]
    %   p  : model parameters
    %   Ts : sampling interval [s]
    %
    % Outputs:
    %   Xpred : 4-by-(N+1) predicted masses, including x0
    %   Zpred : 2-by-N predicted levels at Ts,...,N*Ts [cm]

    N = size(U,2);

    Xpred = zeros(4,N+1);
    Zpred = zeros(2,N);

    Xpred(:,1) = x0;

    for j = 1:N

        uj = U(:,j);

        % Constant command and disturbances over this interval
        [~,Xinterval] = ode15s( ...
            @(time,state) ModifiedFourTankSystem( ...
                time,state,uj,p,d), ...
            [(j-1)*Ts, j*Ts], ...
            Xpred(:,j));

        Xpred(:,j+1) = Xinterval(end,:)';

        Zpred(:,j) = FourTankSystemOutput(Xpred(:,j+1),p);
    end

end
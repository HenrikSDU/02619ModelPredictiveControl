function PlotResponse(simOut, zSetpoint, us, sc)
    tMin        = simOut.t(:) / 60;
    nz          = size(simOut.z, 1);
    nu          = size(simOut.u, 1);
    hasEstimate = ~strcmpi(simOut.kfType, 'true');
    zEstimated  = sc.Cz * (simOut.xHat - sc.xss) + simOut.z(:, 1) - sc.Cz * (simOut.x(:, 1) - sc.xss);

    figure('Color', 'w');

    for i = 1:nz
        subplot(2, 2, i);
        plot(tMin, simOut.z(i, :), 'LineWidth', 1.5);
        hold on;
        if hasEstimate
            plot(tMin, zEstimated(i, :), '--', 'LineWidth', 1.2);
            yline(zSetpoint(i), 'k:');
            legend(sc.levelLabel, 'Estimated level', 'Setpoint', 'Location', 'best');
        else
            yline(zSetpoint(i), 'k--');
            legend(sc.levelLabel, 'Setpoint', 'Location', 'best');
        end
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]', i));
        grid on;
    end

    for i = 1:nu
        subplot(2, 2, 2 + i);
        stairs(tMin(1:end - 1), simOut.u(i, :), 'LineWidth', 1.5);
        hold on;
        yline(us(i), 'k:');
        xlabel('Time [min]');
        ylabel(sprintf('F_%d [cm^3/s]', i));
        legend('Applied flow', 'Nominal flow', 'Location', 'best');
        grid on;
    end

    sgtitle(sc.title);
end
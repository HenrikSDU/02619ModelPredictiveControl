function PlotSoftEconomic(simOut, uMin, uMax, us, cRealized)
    tMin = simOut.t(:) / 60;
    ny   = size(simOut.z, 1);
    nu   = size(simOut.u, 1);

    figure('Color', 'w');
    for i = 1:ny
        subplot(4, 2, i);
        plot(tMin, simOut.z(i, :), 'LineWidth', 1.5);
        hold on;
        plot(tMin, simOut.hHat(i, :), '--', 'LineWidth', 1.2);
        stairs(tMin, simOut.zRef(i, :), 'r--', 'LineWidth', 1.1);
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]', i));
        legend('True level', 'CD-EKF estimate', 'Min reference', 'Location', 'best');
        grid on;
    end
    for i = 1:nu
        subplot(4, 2, ny + i);
        stairs(tMin(1:end-1), simOut.u(i, :), 'LineWidth', 1.5);
        hold on;
        yline(uMin(i), 'r--');
        yline(uMax(i), 'r--');
        yline(us(i), 'k:');
        xlabel('Time [min]');
        ylabel(sprintf('F_%d [cm^3/s]', i));
        legend('Applied flow', 'Lower bound', 'Upper bound', 'Nominal flow', ...
               'Location', 'best');
        grid on;
    end
    for i = 1:ny
        subplot(4, 2, 2*ny + i);
        stairs(tMin(2:end), simOut.slack(i, :), 'LineWidth', 1.5);
        xlabel('Time [min]');
        ylabel(sprintf('Slack v_%d [cm]', i));
        grid on;
    end
    for i = 1:nu
        subplot(4, 2, 3*ny + i);
        plot(tMin(1:end-1), cRealized(i, :), 'm', 'LineWidth', 1.5);
        xlabel('Time [min]');
        ylabel(sprintf('Cost c_%d', i));
        grid on;
    end
    sgtitle('Soft Economic MPC: nonlinear plant and CD-EKF');
end

function PlotAllLevels(simOut)
    tMin = simOut.t(:) / 60;

    figure('Color', 'w');
    for i = 1:4
        subplot(2, 2, i);
        plot(tMin, simOut.h(i, :), 'k', 'LineWidth', 1.4);
        hold on;
        plot(tMin, simOut.hHat(i, :), '--', 'LineWidth', 1.2);
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]', i));
        legend('True', 'Estimated', 'Location', 'best');
        grid on;
    end

    sgtitle('Kalman estimation during MPC control');
end

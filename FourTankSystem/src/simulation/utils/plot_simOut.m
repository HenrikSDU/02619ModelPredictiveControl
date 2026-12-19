function plot_simOut(simOut,cfg)
    tMin = simOut.t(:) / 60;
    
    %% Figure 1: Tank levels (true vs. estimated) and controlled references
    figure('Color', 'w');
    for i = 1:4
        subplot(2, 2, i);
        plot(tMin, simOut.h(i, :), 'LineWidth', 1.5);
        hold on;
        plot(tMin, simOut.hHat(i, :), '--', 'LineWidth', 1.3);
    
        if i <= size(simOut.z, 1)
            if strcmpi(simOut.mpcType, 'nmpc')
                refVal = cfg.r(i, 1);
            else
                refVal = cfg.zss(i) + cfg.r(i, 1);
            end
            yline(refVal, 'k:', 'LineWidth', 1.2);
            legend('True level', 'Estimated level', 'Reference', 'Location', 'best');
        else
            legend('True level', 'Estimated level', 'Location', 'best');
        end
    
        xlabel('Time [min]');
        ylabel(sprintf('h_%d [cm]', i));
        grid on;
    end
    sgtitle(sprintf('Tank Levels (%s | %s | %s | %s)', ...
        simOut.plantType, simOut.kfType, simOut.distType, simOut.mpcType));
    
    %% Figure 2: Pump flows and disturbances (true vs. estimated)
    figure('Color', 'w');
    for i = 1:size(simOut.u, 1)
        subplot(2, 2, i);
        stairs(tMin(1:end-1), simOut.u(i, :), 'LineWidth', 1.5);
        hold on;
        yline(cfg.us(i), 'k:', 'LineWidth', 1.1);
        xlabel('Time [min]');
        ylabel(sprintf('F_%d [cm^3/s]', i));
        legend('Applied flow', 'Nominal flow', 'Location', 'best');
        grid on;
    end
    
    for i = 1:size(simOut.d, 1)
        subplot(2, 2, 2 + i);
        plot(tMin, simOut.d(i, :), 'LineWidth', 1.5);
        hold on;
        plot(tMin, simOut.dHat(i, :), '--', 'LineWidth', 1.3);
        xlabel('Time [min]');
        ylabel(sprintf('F_%d [cm^3/s]', i + 2));
        legend('True disturbance', 'Estimated disturbance', 'Location', 'best');
        grid on;
    end
    sgtitle(sprintf('Inputs and Disturbances (%s | %s | %s | %s)', ...
        simOut.plantType, simOut.kfType, simOut.distType, simOut.mpcType));
    
    %% Figure 3: Output slacks (shown only when active)
    if any(abs(simOut.slack(:)) > 1e-9)
        figure('Color', 'w');
        for i = 1:size(simOut.slack, 1)
            subplot(size(simOut.slack, 1), 1, i);
            stairs(tMin(2:end), simOut.slack(i, :), 'LineWidth', 1.5);
            xlabel('Time [min]');
            ylabel(sprintf('Slack %d [cm]', i));
            grid on;
        end
        sgtitle(sprintf('Output Slacks (%s)', simOut.mpcType));
    end

end
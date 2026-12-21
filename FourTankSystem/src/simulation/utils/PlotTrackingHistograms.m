function PlotTrackingHistograms(simResults, labels)
    nRuns = numel(simResults);

    palette = [0.27, 0.35, 0.85;   % Blue
               0.65, 0.12, 0.12;   % Dark red
               0.08, 0.55, 0.25;   % Green
               0.85, 0.45, 0.10;   % Orange
               0.48, 0.22, 0.65;   % Purple
               0.15, 0.55, 0.65];  % Teal

    edges = -6:0.1:6;

    figure('Color', 'w');
    tiledlayout(nRuns, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    for r = 1:nRuns
        simOut = simResults{r};
        col    = palette(mod(r - 1, size(palette, 1)) + 1, :);

        errVec = reshape(simOut.zRef - simOut.z, [], 1);
        duVec  = reshape(diff(simOut.u, 1, 2), [], 1);

        % Left column: Tracking errors
        ax1 = nexttile(2 * r - 1);
        histogram(ax1, errVec, edges, ...
                  'FaceColor', col, 'FaceAlpha', 0.78, ...
                  'EdgeColor', 'k', 'EdgeAlpha', 0.35, 'LineWidth', 0.4);
        xlim(ax1, [-6, 6]);
        xticks(ax1, -6:2:6);
        ylabel(ax1, 'Frequency');
        title(ax1, sprintf('%s — Tracking error', labels{r}));
        grid(ax1, 'on');
        box(ax1, 'on');
        if r == nRuns
            xlabel(ax1, 'Level [cm]');
        end

        % Right column: Rate of change in MVs
        ax2 = nexttile(2 * r);
        histogram(ax2, duVec, edges, ...
                  'FaceColor', col, 'FaceAlpha', 0.78, ...
                  'EdgeColor', 'k', 'EdgeAlpha', 0.35, 'LineWidth', 0.4);
        xlim(ax2, [-6, 6]);
        xticks(ax2, -6:2:6);
        title(ax2, sprintf('%s — MV rate of change', labels{r}));
        grid(ax2, 'on');
        box(ax2, 'on');
        if r == nRuns
            xlabel(ax2, 'Flow [cm^3/s]');
        end
    end
end

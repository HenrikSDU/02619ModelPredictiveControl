function MakeMPCMovie(simResults, labels, videoFile, titleStr, pastMinutes, frameStep)
% Render a multi-controller receding-horizon MPC movie with a 4x2 plot grid
% and a dedicated right-hand live performance metrics scorecard (supports 7+ controllers).

    if isstruct(simResults)
        simResults = {simResults};
    end
    nRuns = numel(simResults);

    if nargin < 2 || isempty(labels)
        labels = arrayfun(@(r) sprintf('Controller %d', r), 1:nRuns, 'UniformOutput', false);
    end
    if nargin < 5 || isempty(pastMinutes), pastMinutes = 1.5; end
    if nargin < 6 || isempty(frameStep),   frameStep   = 3;   end

    outDir = fileparts(videoFile);
    if ~isempty(outDir) && ~exist(outDir, 'dir')
        mkdir(outDir);
    end

    tMin  = simResults{1}.t(:) / 60;
    TsMin = tMin(2) - tMin(1);
    N     = numel(tMin);
    Npred = size(simResults{1}.uPlan, 2);
    HMin  = Npred * TsMin;

    % Bright, high-contrast 8-color palette (supports 7+ controllers without repeating)
    palette = [0.00, 0.45, 0.90;   % Bright Blue
               0.90, 0.22, 0.21;   % Bright Red
               0.00, 0.70, 0.35;   % Bright Emerald
               0.98, 0.55, 0.00;   % Bright Orange
               0.62, 0.25, 0.88;   % Bright Purple
               0.00, 0.72, 0.85;   % Bright Cyan
               0.88, 0.15, 0.62;   % Bright Magenta
               0.45, 0.55, 0.10];  % Olive Green
    cShade  = [0.92, 0.92, 0.92];

    % Global y-axis limits across all runs
    allZ = simResults{1}.zRef;
    allU = [];
    allD = simResults{1}.d;
    for r = 1:nRuns
        allZ = [allZ, simResults{r}.z]; %#ok<AGROW>
        allU = [allU, simResults{r}.u]; %#ok<AGROW>
        allD = [allD, simResults{r}.dHat]; %#ok<AGROW>
    end
    zLims = [min(allZ, [], 2) - 1.5, max(allZ, [], 2) + 1.5];
    uLims = [max(0, min(allU, [], 2) - 25), max(allU, [], 2) + 25];
    dLims = [min(allD, [], 2) - 10, max(allD, [], 2) + 10];

    fig = figure('Color', 'w', 'Position', [30, 30, 1440, 940]);
    tl  = tiledlayout(4, 3, 'TileSpacing', 'compact', 'Padding', 'normal');

    % Preallocate persistent graphics handles
    axZ = gobjects(1, 2); axU = gobjects(1, 2); axD = gobjects(1, 2); axFull = gobjects(1, 2);
    pShadeZ = gobjects(1, 2); pShadeU = gobjects(1, 2); pShadeD = gobjects(1, 2); pShadeFull = gobjects(1, 2);
    hRefZ = gobjects(1, 2); hTrueD = gobjects(1, 2); hRefFull = gobjects(1, 2);
    hCurZ = gobjects(1, 2); hCurU = gobjects(1, 2); hCurD = gobjects(1, 2); hCurFull = gobjects(1, 2);

    hPastZ = gobjects(nRuns, 2); hActZ = gobjects(nRuns, 2); hPredZ = gobjects(nRuns, 2);
    hPastU = gobjects(nRuns, 2); hActU = gobjects(nRuns, 2); hPredU = gobjects(nRuns, 2);
    hEstD  = gobjects(nRuns, 2); hPredD = gobjects(nRuns, 2);
    hFullZ = gobjects(nRuns, 2); hFullPredZ = gobjects(nRuns, 2);

    % Row 1: Tank levels h1, h2 (tiles 1, 2)
    for i = 1:2
        axZ(i) = nexttile(i);
        hold(axZ(i), 'on');
        pShadeZ(i) = patch(axZ(i), nan(1,4), [zLims(i,1), zLims(i,1), zLims(i,2), zLims(i,2)], cShade, 'EdgeColor', 'none');
        hRefZ(i)   = stairs(axZ(i), nan, nan, 'k--', 'LineWidth', 1.1);
        for r = 1:nRuns
            col = palette(mod(r - 1, size(palette, 1)) + 1, :);
            hPastZ(r, i) = plot(axZ(i), nan, nan, '-',  'Color', col, 'LineWidth', 1.4);
            hActZ(r, i)  = plot(axZ(i), nan, nan, '-.', 'Color', col, 'LineWidth', 1.2);
            hPredZ(r, i) = plot(axZ(i), nan, nan, '-',  'Color', col, 'LineWidth', 2.2);
        end
        hCurZ(i) = plot(axZ(i), [nan nan], zLims(i, :), 'k-', 'LineWidth', 0.9);
        ylim(axZ(i), zLims(i, :));
        ylabel(axZ(i), sprintf('h_%d [cm]', i));
        grid(axZ(i), 'on'); box(axZ(i), 'on');
    end

    % Row 2: Pump flows F1, F2 (tiles 4, 5)
    for i = 1:2
        axU(i) = nexttile(3 + i);
        hold(axU(i), 'on');
        pShadeU(i) = patch(axU(i), nan(1,4), [uLims(i,1), uLims(i,1), uLims(i,2), uLims(i,2)], cShade, 'EdgeColor', 'none');
        for r = 1:nRuns
            col = palette(mod(r - 1, size(palette, 1)) + 1, :);
            hPastU(r, i) = stairs(axU(i), nan, nan, '-',  'Color', col, 'LineWidth', 1.4);
            hActU(r, i)  = stairs(axU(i), nan, nan, '-.', 'Color', col, 'LineWidth', 1.2);
            hPredU(r, i) = stairs(axU(i), nan, nan, '-',  'Color', col, 'LineWidth', 2.2);
        end
        hCurU(i) = plot(axU(i), [nan nan], uLims(i, :), 'k-', 'LineWidth', 0.9);
        ylim(axU(i), uLims(i, :));
        ylabel(axU(i), sprintf('F_%d [cm^3/s]', i));
        grid(axU(i), 'on'); box(axU(i), 'on');
    end

    % Row 3: Disturbances F3, F4 (tiles 7, 8)
    for i = 1:2
        axD(i) = nexttile(6 + i);
        hold(axD(i), 'on');
        pShadeD(i) = patch(axD(i), nan(1,4), [dLims(i,1), dLims(i,1), dLims(i,2), dLims(i,2)], cShade, 'EdgeColor', 'none');
        hTrueD(i)  = plot(axD(i), nan, nan, 'k-', 'LineWidth', 0.9);
        for r = 1:nRuns
            col = palette(mod(r - 1, size(palette, 1)) + 1, :);
            hEstD(r, i)  = plot(axD(i), nan, nan, '-', 'Color', col, 'LineWidth', 1.3);
            hPredD(r, i) = plot(axD(i), nan, nan, '-', 'Color', col, 'LineWidth', 2.0);
        end
        hCurD(i) = plot(axD(i), [nan nan], dLims(i, :), 'k-', 'LineWidth', 0.9);
        ylim(axD(i), dLims(i, :));
        ylabel(axD(i), sprintf('F_%d [cm^3/s]', i + 2));
        grid(axD(i), 'on'); box(axD(i), 'on');
    end

    % Row 4: Expanding overview 0 to tk + H (tiles 10, 11)
    for i = 1:2
        axFull(i) = nexttile(9 + i);
        hold(axFull(i), 'on');
        pShadeFull(i) = patch(axFull(i), [0 0 0 0], [zLims(i,1), zLims(i,1), zLims(i,2), zLims(i,2)], cShade, 'EdgeColor', 'none');
        hRefFull(i)   = stairs(axFull(i), nan, nan, 'k--', 'LineWidth', 1.1);
        for r = 1:nRuns
            col = palette(mod(r - 1, size(palette, 1)) + 1, :);
            hFullZ(r, i)     = plot(axFull(i), nan, nan, '-', 'Color', col, 'LineWidth', 1.3);
            hFullPredZ(r, i) = plot(axFull(i), nan, nan, '-', 'Color', col, 'LineWidth', 2.2);
        end
        hCurFull(i) = plot(axFull(i), [0 0], zLims(i, :), 'k-', 'LineWidth', 0.9);
        ylim(axFull(i), zLims(i, :));
        xlabel(axFull(i), 'Elapsed Time + Horizon [min]');
        ylabel(axFull(i), sprintf('h_%d [cm]', i));
        grid(axFull(i), 'on'); box(axFull(i), 'on');
    end

    % Column 3 (spanning all 4 rows): Live Performance Scorecard
    axScore = nexttile(3, [4, 1]);
    axis(axScore, 'off');
    xlim(axScore, [0, 1]);
    ylim(axScore, [0, 1]);
    hold(axScore, 'on');

    text(axScore, 0.02, 0.97, 'Live Performance Criteria', ...
         'FontSize', 11, 'FontWeight', 'bold', 'VerticalAlignment', 'top');
    plot(axScore, [0.02, 0.98], [0.935, 0.935], 'k-', 'LineWidth', 1.0);

    hScoreText = gobjects(1, nRuns);
    rowStep = min(0.11, 0.88 / max(nRuns, 1));
    for r = 1:nRuns
        col  = palette(mod(r - 1, size(palette, 1)) + 1, :);
        yTop = 0.91 - (r - 1) * rowStep;

        % Color swatch + Controller label
        plot(axScore, [0.02, 0.10], [yTop - 0.012, yTop - 0.012], '-', 'Color', col, 'LineWidth', 3.0);
        text(axScore, 0.12, yTop, labels{r}, ...
             'FontSize', 9.5, 'FontWeight', 'bold', 'VerticalAlignment', 'top');

        % Live NISE / NIAE / NISdU readout line right below the label
        hScoreText(r) = text(axScore, 0.12, yTop - 0.032, ...
                     'NISE: 0.0000 | NIAE: 0.0000 | NIS\DeltaU: 0.0000', ...
                     'FontSize', 8.8, 'FontName', 'FixedWidth', 'VerticalAlignment', 'top');

    end

    % Compact top legend (line styles only, since colors are in the right scorecard)
    hStylePred = plot(axZ(1), nan, nan, 'k-',  'LineWidth', 2.2);
    hStyleAct  = plot(axZ(1), nan, nan, 'k-.', 'LineWidth', 1.2);
    lgd = legend([hStylePred, hStyleAct, hRefZ(1)], ...
                 {'Thick solid: MPC Prediction', 'Dash-dot: Actual in horizon', 'Dashed: Reference / True d'}, ...
                 'Orientation', 'horizontal', 'NumColumns', 3, ...
                 'FontSize', 9.5, 'AutoUpdate', 'off');
    lgd.Layout.Tile = 'north';

    hTitle = title(tl, titleStr, 'FontWeight', 'bold', 'FontSize', 11);

    vw = VideoWriter(videoFile, 'MPEG-4');
    vw.FrameRate = 7.5;
    vw.Quality   = 90;
    open(vw);

    for k = 1:frameStep:(N - 1)
        tk       = tMin(k);
        xWin     = [tk - pastMinutes, tk + HMin];
        xFullMax = max(tk + HMin, TsMin);
        kPast0   = max(1, find(tMin >= xWin(1), 1, 'first'));
        kFut1    = min(N, k + Npred);
        kFutU    = min(N - 1, k + Npred - 1);
        tPredZ   = tk + (1:Npred) * TsMin;
        tPredU   = tk + (0:Npred-1) * TsMin;
        shadeX   = [xWin(1), tk, tk, xWin(1)];

        for i = 1:2
            set(pShadeZ(i), 'XData', shadeX);
            set(hRefZ(i),   'XData', tMin(kPast0:kFut1), 'YData', simResults{1}.zRef(i, kPast0:kFut1));
            set(hCurZ(i),   'XData', [tk, tk]);
            xlim(axZ(i), xWin);

            set(pShadeU(i), 'XData', shadeX);
            set(hCurU(i),   'XData', [tk, tk]);
            xlim(axU(i), xWin);

            set(pShadeD(i), 'XData', shadeX);
            set(hTrueD(i),  'XData', tMin(kPast0:kFut1), 'YData', simResults{1}.d(i, kPast0:kFut1));
            set(hCurD(i),   'XData', [tk, tk]);
            xlim(axD(i), xWin);

            set(pShadeFull(i), 'XData', [0, tk, tk, 0]);
            set(hRefFull(i),   'XData', tMin(1:kFut1), 'YData', simResults{1}.zRef(i, 1:kFut1));
            set(hCurFull(i),   'XData', [tk, tk]);
            xlim(axFull(i), [0, xFullMax]);

            for r = 1:nRuns
                simOut = simResults{r};

                set(hPastZ(r, i), 'XData', tMin(kPast0:k), 'YData', simOut.z(i, kPast0:k));
                set(hActZ(r, i),  'XData', tMin(k:kFut1),  'YData', simOut.z(i, k:kFut1));
                set(hPredZ(r, i), 'XData', [tk, tPredZ],   'YData', [simOut.z(i, k), simOut.zPlan(i, :, k)]);
                if k > 1
                    set(hPastU(r, i), 'XData', tMin(kPast0:k), 'YData', simOut.u(i, kPast0:k));
                end
                set(hActU(r, i),  'XData', tMin(k:kFutU), 'YData', simOut.u(i, k:kFutU));
                set(hPredU(r, i), 'XData', tPredU,        'YData', simOut.uPlan(i, :, k));
                set(hEstD(r, i),  'XData', tMin(kPast0:k), 'YData', simOut.dHat(i, kPast0:k));
                set(hPredD(r, i), 'XData', [tk, tPredZ],   'YData', repmat(simOut.dHat(i, k), 1, Npred + 1));
                set(hFullZ(r, i),     'XData', tMin(1:k),    'YData', simOut.z(i, 1:k));
                set(hFullPredZ(r, i), 'XData', [tk, tPredZ], 'YData', [simOut.z(i, k), simOut.zPlan(i, :, k)]);
            end
        end
        % Update right-hand live metrics scorecard
        for r = 1:nRuns
            e_k   = simResults{r}.zRef(:, 1:k) - simResults{r}.z(:, 1:k);
            nise  = mean(sum(e_k.^2, 1));
            niae  = mean(sum(abs(e_k), 1));
            if k > 1
                du_k  = diff(simResults{r}.u(:, 1:k), 1, 2);
                nisdu = mean(sum(du_k.^2, 1));
            else
                nisdu = 0;
            end
            set(hScoreText(r), 'String', sprintf('NISE: %.4f | NIAE: %.4f | NIS\\DeltaU: %.4f', ...
                nise, niae, nisdu));

        end
        set(hTitle, 'String', sprintf('%s  (t = %.2f min)', titleStr, tk));
        drawnow limitrate;
        writeVideo(vw, getframe(fig));
    end
    close(vw);
    close(fig);
    fprintf('Saved movie to %s\n', videoFile);
end
function printLangevinMetrics(Htrue, Hstat, Hdyn, Dtrue, Dstat, Ddyn, labelStr, Hcdekf, Dcdekf)
    hasCDEKF = (nargin >= 9) && ~isempty(Hcdekf) && ~isempty(Dcdekf);
    fprintf('\n=== %s ===\n', labelStr);

    Tank         = (1:4)';
    RMSE_static  = sqrt(mean((Hstat - Htrue).^2, 2));
    RMSE_dynamic = sqrt(mean((Hdyn  - Htrue).^2, 2));

    if hasCDEKF
        RMSE_cdekf = sqrt(mean((Hcdekf - Htrue).^2, 2));
        disp(table(Tank, RMSE_static, RMSE_dynamic, RMSE_cdekf));
    else
        disp(table(Tank, RMSE_static, RMSE_dynamic));
    end

    Disturbance  = {'F3'; 'F4'};
    RMSE_static  = sqrt(mean((Dstat - Dtrue).^2, 2));
    RMSE_dynamic = sqrt(mean((Ddyn  - Dtrue).^2, 2));

    if hasCDEKF
        RMSE_cdekf = sqrt(mean((Dcdekf - Dtrue).^2, 2));
        disp(table(Disturbance, RMSE_static, RMSE_dynamic, RMSE_cdekf));
    else
        disp(table(Disturbance, RMSE_static, RMSE_dynamic));
    end
end

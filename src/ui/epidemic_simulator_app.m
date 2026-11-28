function app = epidemic_simulator_app()
% EPIDEMIC_SIMULATOR_APP Interfaz Grafica de Usuario (GUI v0.9-beta).
% Desarrollada con MATLAB App Building Components (uifigure / uiaxes).
%
% Permite:
%   - Carga de datasets clinicos (BMJ 1978, datos faltantes, sintetico).
%   - Reconstruccion de vacios mediante Splines Cubicos o Lagrange propios.
%   - Calibracion por minimos cuadrados (Gauss o LU).
%   - Simulacion RK4 para modelos SIR / SEIR.
%   - Visualizacion cientifica y metricas de pico y R0.
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

    % Anadir rutas internas
    base_dir = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(base_dir, 'numerics'));
    addpath(fullfile(base_dir, 'models'));

    app.fig = uifigure('Name', 'Simulador Epidemiologico SIR/SEIR — UNSA EPIS (v0.9-beta)', ...
                       'Position', [80, 60, 1180, 720], ...
                       'Color', [0.96, 0.96, 0.98]);

    % Estado interno de la aplicacion
    app.data.t_raw = [];
    app.data.I_raw = [];
    app.data.R_raw = [];
    app.data.t_interp = [];
    app.data.I_interp = [];
    app.data.R_interp = [];
    app.data.missing_mask = [];
    app.sim.t = [];
    app.sim.Y = [];
    app.sim.beta = 1.66;
    app.sim.gamma = 0.44;
    app.sim.R0 = 3.77;

    % Grid principal (2 columnas: Panel de Control y Panel de Graficas)
    grid_main = uigridlayout(app.fig, [1, 2]);
    grid_main.ColumnWidth = {340, '1x'};
    grid_main.Padding = [15, 15, 15, 15];
    grid_main.RowHeight = {'1x'};

    % -------------------------------------------------------------
    % PANEL IZQUIERDO: CONTROLES Y PARAMETROS
    % -------------------------------------------------------------
    pnl_ctrl = uipanel(grid_main, 'Title', 'PARAMETROS Y CONFIGURACION', ...
                       'FontWeight', 'bold', 'FontSize', 12, ...
                       'BackgroundColor', [1, 1, 1]);
    grid_ctrl = uigridlayout(pnl_ctrl, [15, 2]);
    grid_ctrl.RowHeight = repmat({28}, 1, 15);
    grid_ctrl.ColumnWidth = {'1x', '1x'};

    % 1. Dataset Selector
    uilabel(grid_ctrl, 'Text', 'Dataset Clinico:', 'FontWeight', 'bold');
    app.dd_dataset = uidropdown(grid_ctrl, ...
        'Items', {'Influenza (20% Vacios)', 'Influenza (Completo)', 'Sintetico Control'}, ...
        'ItemsData', {1, 2, 3}, 'Value', 1);

    % 2. Metodo de Interpolacion
    uilabel(grid_ctrl, 'Text', 'Metodo Interpolacion:', 'FontWeight', 'bold');
    app.dd_interp = uidropdown(grid_ctrl, ...
        'Items', {'Splines Cubicos', 'Lagrange'}, ...
        'ItemsData', {'spline', 'lagrange'}, 'Value', 'spline');

    % 3. Modelo Epidemiologico
    uilabel(grid_ctrl, 'Text', 'Modelo:', 'FontWeight', 'bold');
    app.dd_model = uidropdown(grid_ctrl, ...
        'Items', {'SIR Clasico', 'SEIR (con Latencia)'}, ...
        'ItemsData', {'sir', 'seir'}, 'Value', 'sir');

    % 4. Poblacion N
    uilabel(grid_ctrl, 'Text', 'Poblacion N:');
    app.ef_N = uieditfield(grid_ctrl, 'numeric', 'Value', 763);

    % 5. Infectados Iniciales I0
    uilabel(grid_ctrl, 'Text', 'Infectados I0:');
    app.ef_I0 = uieditfield(grid_ctrl, 'numeric', 'Value', 3);

    % 6. Paso de Integracion h
    uilabel(grid_ctrl, 'Text', 'Paso RK4 (h dias):');
    app.ef_h = uieditfield(grid_ctrl, 'numeric', 'Value', 0.05);

    % 7. Horizonte Temporal T
    uilabel(grid_ctrl, 'Text', 'Horizonte (dias):');
    app.ef_T = uieditfield(grid_ctrl, 'numeric', 'Value', 14);

    % 8. Calibracion de Parametros
    app.btn_calibrate = uibutton(grid_ctrl, 'push', ...
        'Text', 'Calibrar Parametros (LSQ)', ...
        'FontWeight', 'bold', 'BackgroundColor', [0.85, 0.92, 0.98]);
    app.btn_calibrate.Layout.Column = [1, 2];

    % 9. Parametros beta y gamma
    uilabel(grid_ctrl, 'Text', 'Beta (contagio):');
    app.ef_beta = uieditfield(grid_ctrl, 'numeric', 'Value', 1.66);

    uilabel(grid_ctrl, 'Text', 'Gamma (recuperacion):');
    app.ef_gamma = uieditfield(grid_ctrl, 'numeric', 'Value', 0.44);

    % 10. Intervencion: dia y eficacia
    uilabel(grid_ctrl, 'Text', 'Dia Cuarentena (t_int):');
    app.ef_tint = uieditfield(grid_ctrl, 'numeric', 'Value', 5);

    uilabel(grid_ctrl, 'Text', 'Reduccion Beta (%):');
    app.sld_alpha = uislider(grid_ctrl, 'Limits', [0, 100], 'Value', 0);

    % 11. Boton de Simulacion
    app.btn_run = uibutton(grid_ctrl, 'push', ...
        'Text', 'EJECUTAR SIMULACION RK4', ...
        'FontWeight', 'bold', 'FontSize', 12, ...
        'BackgroundColor', [0.22, 0.65, 0.35], 'FontColor', [1, 1, 1]);
    app.btn_run.Layout.Column = [1, 2];

    % 12. Boton de Exportacion
    app.btn_export = uibutton(grid_ctrl, 'push', ...
        'Text', 'Exportar Resultados CSV / PNG', ...
        'BackgroundColor', [0.93, 0.93, 0.93]);
    app.btn_export.Layout.Column = [1, 2];

    % -------------------------------------------------------------
    % PANEL DERECHO: VISUALIZACION Y METRICAS
    % -------------------------------------------------------------
    pnl_view = uipanel(grid_main, 'Title', 'RESULTADOS NUMERICOS Y VISUALIZACION CIENTIFICA', ...
                       'FontWeight', 'bold', 'FontSize', 12, ...
                       'BackgroundColor', [1, 1, 1]);
    grid_view = uigridlayout(pnl_view, [2, 1]);
    grid_view.RowHeight = {'1x', 140};

    % Ejes principales
    app.ax = uiaxes(grid_view);
    app.ax.Box = 'on';
    app.ax.XGrid = 'on';
    app.ax.YGrid = 'on';
    title(app.ax, 'Dinamica Epidemiologica SIR: Datos Clinicos vs Simulacion RK4', 'FontSize', 13);
    xlabel(app.ax, 'Tiempo (dias)', 'FontSize', 11);
    ylabel(app.ax, 'Numero de Individuos', 'FontSize', 11);

    % Panel de metricas y estado
    pnl_metrics = uipanel(grid_view, 'Title', 'Indicadores Clave de Desempeno (KPIs)', ...
                          'FontWeight', 'bold', 'BackgroundColor', [0.97, 0.98, 1]);
    grid_kpi = uigridlayout(pnl_metrics, [2, 3]);
    grid_kpi.RowHeight = {35, 35};

    app.lbl_r0 = uilabel(grid_kpi, 'Text', 'R0: 3.77', 'FontSize', 12, 'FontWeight', 'bold');
    app.lbl_peak_I = uilabel(grid_kpi, 'Text', 'Pico I(t): -- ind.', 'FontSize', 12);
    app.lbl_peak_t = uilabel(grid_kpi, 'Text', 'Dia del Pico: -- d', 'FontSize', 12);
    app.lbl_conserv = uilabel(grid_kpi, 'Text', 'Conservacion: |S+I+R-N| < 1e-10', 'FontSize', 11);
    app.lbl_rmse = uilabel(grid_kpi, 'Text', 'RMSE Clinico: --', 'FontSize', 11);
    app.lbl_status = uilabel(grid_kpi, 'Text', 'Estado: Listo (v0.9-beta)', 'FontSize', 11, 'FontColor', [0, 0.5, 0]);

    % Callbacks
    app.btn_calibrate.ButtonPushedFcn = @(~, ~) callback_calibrate(app);
    app.btn_run.ButtonPushedFcn       = @(~, ~) callback_run(app);
    app.btn_export.ButtonPushedFcn    = @(~, ~) callback_export(app);

    % Carga inicial por defecto
    load_selected_dataset(app);
end

% -------------------------------------------------------------
% FUNCIONES AUXILIARES Y CALLBACKS
% -------------------------------------------------------------

function load_selected_dataset(app)
    base_dir = fileparts(fileparts(mfilename('fullpath')));
    ds_type = app.dd_dataset.Value;

    if ds_type == 1
        fpath = fullfile(base_dir, '..', 'data', 'influenza_campus_faltantes_20pct.csv');
    elseif ds_type == 2
        fpath = fullfile(base_dir, '..', 'data', 'influenza_campus_completo.csv');
    else
        fpath = fullfile(base_dir, '..', 'data', 'sir_sintetico_validacion.csv');
    end

    if exist(fpath, 'file')
        raw = readtable(fpath);

        % Tiempo
        if ismember('day', raw.Properties.VariableNames)
            app.data.t_raw = raw.day;
        else
            app.data.t_raw = raw.dia;
        end

        % Infectados
        if ismember('in_bed', raw.Properties.VariableNames)
            app.data.I_raw = raw.in_bed;
        elseif ismember('I_missing', raw.Properties.VariableNames)
            app.data.I_raw = raw.I_missing;
        elseif ismember('I_true', raw.Properties.VariableNames)
            app.data.I_raw = raw.I_true;
        else
            app.data.I_raw = raw.infectados_activos;
        end

        % Recuperados
        if ismember('convalescent', raw.Properties.VariableNames)
            app.data.R_raw = raw.convalescent;
        elseif ismember('R_missing', raw.Properties.VariableNames)
            app.data.R_raw = raw.R_missing;
        elseif ismember('R_true', raw.Properties.VariableNames)
            app.data.R_raw = raw.R_true;
        elseif ismember('recuperados', raw.Properties.VariableNames)
            app.data.R_raw = raw.recuperados;
        else
            app.data.R_raw = zeros(size(app.data.I_raw));
        end
        app.data.missing_mask = isnan(app.data.I_raw);
    end
end

function callback_calibrate(app)
    load_selected_dataset(app);
    t = app.data.t_raw;
    I = app.data.I_raw;
    R = app.data.R_raw;
    N = app.ef_N.Value;

    % Reconstruir vacios si existen
    valid = ~isnan(I);
    if any(~valid)
        if strcmp(app.dd_interp.Value, 'spline')
            I_recon = cubic_spline_interp(t(valid), I(valid), t);
            R_recon = cubic_spline_interp(t(valid), R(valid), t);
        else
            I_recon = lagrange_interp(t(valid), I(valid), t);
            R_recon = lagrange_interp(t(valid), R(valid), t);
        end
        app.data.I_interp = I_recon;
        app.data.R_interp = R_recon;
    else
        I_recon = I;
        R_recon = R;
    end

    [b, g, r0, ~] = calibrate_sir_lsq(t, I_recon, R_recon, N, 'gauss');
    app.ef_beta.Value = round(b, 4);
    app.ef_gamma.Value = round(g, 4);
    app.lbl_r0.Text = sprintf('R0: %.2f (Calibrado)', r0);
    app.lbl_status.Text = 'Estado: Calibracion completada.';
end

function callback_run(app)
    load_selected_dataset(app);
    N = app.ef_N.Value;
    I0 = app.ef_I0.Value;
    h = app.ef_h.Value;
    T = app.ef_T.Value;
    beta = app.ef_beta.Value;
    gamma = app.ef_gamma.Value;
    t_int = app.ef_tint.Value;
    alpha_pct = app.sld_alpha.Value;
    alpha = 1.0 - (alpha_pct / 100.0);

    t_span = [0, T];
    model_type = app.dd_model.Value;

    params.N = N;
    params.beta = beta;
    params.gamma = gamma;
    params.t_int = t_int;
    params.alpha = alpha;

    if strcmp(model_type, 'sir')
        S0 = N - I0;
        R0 = 0;
        y0 = [S0; I0; R0];
        [t_sim, Y_sim] = rk4_solver(@(t, y) sir_ode(t, y, params), t_span, y0, h);
    else
        params.sigma = 0.5; % Periodo de latencia promedio de 2 dias
        E0 = 5;
        S0 = N - I0 - E0;
        R0 = 0;
        y0 = [S0; E0; I0; R0];
        [t_sim, Y_sim] = rk4_solver(@(t, y) seir_ode(t, y, params), t_span, y0, h);
    end

    app.sim.t = t_sim;
    app.sim.Y = Y_sim;

    % Graficar en app.ax
    cla(app.ax);
    hold(app.ax, 'on');

    if strcmp(model_type, 'sir')
        plot(app.ax, t_sim, Y_sim(:, 1), 'b-', 'LineWidth', 1.8, 'DisplayName', 'Susceptibles S(t)');
        plot(app.ax, t_sim, Y_sim(:, 2), 'r-', 'LineWidth', 2.2, 'DisplayName', 'Infectados I(t) RK4');
        plot(app.ax, t_sim, Y_sim(:, 3), 'g-', 'LineWidth', 1.8, 'DisplayName', 'Recuperados R(t)');
        I_curve = Y_sim(:, 2);
    else
        plot(app.ax, t_sim, Y_sim(:, 1), 'b-', 'LineWidth', 1.8, 'DisplayName', 'Susceptibles S(t)');
        plot(app.ax, t_sim, Y_sim(:, 2), 'm--', 'LineWidth', 1.6, 'DisplayName', 'Expuestos E(t)');
        plot(app.ax, t_sim, Y_sim(:, 3), 'r-', 'LineWidth', 2.2, 'DisplayName', 'Infectados I(t)');
        plot(app.ax, t_sim, Y_sim(:, 4), 'g-', 'LineWidth', 1.8, 'DisplayName', 'Recuperados R(t)');
        I_curve = Y_sim(:, 3);
    end

    % Graficar datos clinicos observados y vacios
    t_raw = app.data.t_raw;
    I_raw = app.data.I_raw;
    if ~isempty(t_raw)
        valid = ~isnan(I_raw);
        plot(app.ax, t_raw(valid), I_raw(valid), 'ko', 'MarkerFaceColor', [0.2, 0.2, 0.2], ...
             'MarkerSize', 6, 'DisplayName', 'Datos Clinicos Reales');
        if any(~valid) && ~isempty(app.data.I_interp)
            plot(app.ax, t_raw(~valid), app.data.I_interp(~valid), 's', 'MarkerEdgeColor', [0.8, 0.2, 0.2], ...
                 'MarkerFaceColor', [1, 0.8, 0.8], 'MarkerSize', 8, 'LineWidth', 1.5, ...
                 'DisplayName', 'Puntos Interpolados (20% vacios)');
        end
    end

    % Linea vertical de intervencion si aplica
    if alpha < 0.99 && t_int < T
        xline(app.ax, t_int, 'k:', 'LineWidth', 1.5, 'DisplayName', sprintf('Intervencion (t=%.1f d)', t_int));
    end

    hold(app.ax, 'off');
    legend(app.ax, 'Location', 'northeast', 'FontSize', 9);

    % Actualizar KPIs
    [max_I, idx_max] = max(I_curve);
    t_peak = t_sim(idx_max);
    conserv_err = max(abs(sum(Y_sim, 2) - N));

    app.lbl_peak_I.Text = sprintf('Pico I(t): %.1f ind.', max_I);
    app.lbl_peak_t.Text = sprintf('Dia del Pico: %.2f d', t_peak);
    app.lbl_conserv.Text = sprintf('Conservacion: |err| = %.2e', conserv_err);

    % Calculo de RMSE clinico
    if ~isempty(app.data.t_raw)
        valid = ~isnan(app.data.I_raw);
        if any(valid)
            t_obs = app.data.t_raw(valid);
            I_obs = app.data.I_raw(valid);
            I_sim_at_obs = zeros(size(t_obs));
            for io = 1:length(t_obs)
                [~, min_idx] = min(abs(t_sim - t_obs(io)));
                I_sim_at_obs(io) = I_curve(min_idx);
            end
            rmse_val = sqrt(mean((I_sim_at_obs - I_obs).^2));
            app.lbl_rmse.Text = sprintf('RMSE Clinico: %.2f', rmse_val);
        end
    end

    app.lbl_status.Text = 'Estado: Simulacion completada con exito.';
end

function callback_export(app)
    % BUG-02 en Beta v0.9: Exportacion basica a archivo temporal
    if isempty(app.sim.t)
        disp('Aviso [v0.9-beta]: Ejecute primero una simulacion antes de exportar.');
        return;
    end
    out_file = fullfile(tempdir, 'simulacion_rk4_beta.csv');
    if size(app.sim.Y, 2) == 4
        T_out = table(app.sim.t, app.sim.Y(:, 1), app.sim.Y(:, 2), app.sim.Y(:, 3), app.sim.Y(:, 4), ...
                      'VariableNames', {'Tiempo', 'S', 'E', 'I', 'R'});
    else
        T_out = table(app.sim.t, app.sim.Y(:, 1), app.sim.Y(:, 2), app.sim.Y(:, 3), ...
                      'VariableNames', {'Tiempo', 'S', 'I', 'R'});
    end
    writetable(T_out, out_file);
    app.lbl_status.Text = sprintf('Exportado temporal: %s', out_file);
end

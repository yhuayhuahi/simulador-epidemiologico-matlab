function app = epidemic_simulator_app(varargin)
% EPIDEMIC_SIMULATOR_APP Interfaz Grafica de Usuario (GUI v1.0-release).
% Desarrollada con MATLAB App Building Components (uifigure / uiaxes).
%
% Caracteristicas Principales:
%   - Carga de datasets clinicos (BMJ 1978, vacios 20%, sintetico o CSV externo).
%   - Reconstruccion de vacios mediante Splines Cubicos Naturales o Lagrange.
%   - Calibracion automatica por minimos cuadrados (Gauss o LU).
%   - Simulacion RK4 para modelos SIR y SEIR con conservacion de masa.
%   - Slider interactivo en tiempo real para intervenciones sanitarias (BUG-01 resuelto).
%   - Exportacion de simulaciones a CSV y graficas PNG a 300 DPI con uiputfile (BUG-02 resuelto).
%   - Validacion preventiva de parametros y alertas modales uialert (BUG-03 resuelto).
%   - Soporte para renderizado headless y captura automatizada (AutoExportScreenshot).
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

    % Parseo de argumentos opcionales
    p = inputParser;
    addParameter(p, 'AutoExportScreenshot', '', @ischar);
    addParameter(p, 'Visible', 'on', @ischar);
    parse(p, varargin{:});
    auto_export_path = p.Results.AutoExportScreenshot;
    fig_visible = p.Results.Visible;

    % Anadir rutas internas de modulos numericos
    base_dir = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(base_dir, 'numerics'));
    addpath(fullfile(base_dir, 'models'));

    app.fig = uifigure('Name', 'Simulador Epidemiologico SIR/SEIR — UNSA EPIS (v1.0-release)', ...
                       'Position', [60, 40, 1220, 750], ...
                       'Color', [0.96, 0.96, 0.98], ...
                       'Visible', fig_visible);

    % Estado interno de datos y simulacion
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
    app.sim.baseline_peak_I = [];

    % Grid principal (2 columnas: Panel de Control y Panel de Visualizacion)
    grid_main = uigridlayout(app.fig, [1, 2]);
    grid_main.ColumnWidth = {360, '1x'};
    grid_main.Padding = [12, 12, 12, 12];
    grid_main.RowHeight = {'1x'};

    % -------------------------------------------------------------
    % PANEL IZQUIERDO: CONTROLES Y CONFIGURACION
    % -------------------------------------------------------------
    pnl_ctrl = uipanel(grid_main, 'Title', 'PARAMETROS Y CONFIGURACION EXPERIMENTAL', ...
                       'FontWeight', 'bold', 'FontSize', 11, ...
                       'BackgroundColor', [1, 1, 1]);
    grid_ctrl = uigridlayout(pnl_ctrl, [17, 2]);
    grid_ctrl.RowHeight = repmat({26}, 1, 17);
    grid_ctrl.ColumnWidth = {'1x', '1x'};

    % 1. Dataset Selector
    uilabel(grid_ctrl, 'Text', 'Dataset Clinico:', 'FontWeight', 'bold');
    app.dd_dataset = uidropdown(grid_ctrl, ...
        'Items', {'Influenza (20% Vacios)', 'Influenza (Completo)', 'Sintetico Control', 'Archivo Externo...'}, ...
        'ItemsData', {1, 2, 3, 4}, 'Value', 1);
    app.dd_dataset.ValueChangedFcn = @(~, ~) callback_dataset_changed(app);

    % 2. Metodo de Interpolacion
    uilabel(grid_ctrl, 'Text', 'Interpolacion Vacios:', 'FontWeight', 'bold');
    app.dd_interp = uidropdown(grid_ctrl, ...
        'Items', {'Splines Cubicos Naturales', 'Polinomio de Lagrange'}, ...
        'ItemsData', {'spline', 'lagrange'}, 'Value', 'spline');

    % 3. Metodo de Solver Lineal
    uilabel(grid_ctrl, 'Text', 'Solver Lineal (LSQ):', 'FontWeight', 'bold');
    app.dd_solver = uidropdown(grid_ctrl, ...
        'Items', {'Eliminacion Gaussiana c/ Pivote', 'Factorizacion LU (PA = LU)'}, ...
        'ItemsData', {'gauss', 'lu'}, 'Value', 'gauss');

    % 4. Modelo Epidemiologico
    uilabel(grid_ctrl, 'Text', 'Modelo Compartimental:', 'FontWeight', 'bold');
    app.dd_model = uidropdown(grid_ctrl, ...
        'Items', {'SIR Clasico', 'SEIR (con Latencia)'}, ...
        'ItemsData', {'sir', 'seir'}, 'Value', 'sir');

    % 5. Poblacion N
    uilabel(grid_ctrl, 'Text', 'Poblacion Total N:');
    app.ef_N = uieditfield(grid_ctrl, 'numeric', 'Value', 763);

    % 6. Infectados Iniciales I0
    uilabel(grid_ctrl, 'Text', 'Infectados Iniciales I0:');
    app.ef_I0 = uieditfield(grid_ctrl, 'numeric', 'Value', 3);

    % 7. Paso de Integracion h
    uilabel(grid_ctrl, 'Text', 'Paso RK4 (h dias):');
    app.ef_h = uieditfield(grid_ctrl, 'numeric', 'Value', 0.05);

    % 8. Horizonte Temporal T
    uilabel(grid_ctrl, 'Text', 'Horizonte T (dias):');
    app.ef_T = uieditfield(grid_ctrl, 'numeric', 'Value', 14);

    % 9. Boton Calibrar Parametros (LSQ)
    app.btn_calibrate = uibutton(grid_ctrl, 'push', ...
        'Text', 'Calibrar Parametros (LSQ)', ...
        'FontWeight', 'bold', 'BackgroundColor', [0.85, 0.92, 0.98]);
    app.btn_calibrate.Layout.Column = [1, 2];

    % 10. Parametros beta y gamma
    uilabel(grid_ctrl, 'Text', 'Tasa Transmision (\beta):');
    app.ef_beta = uieditfield(grid_ctrl, 'numeric', 'Value', 1.66);

    uilabel(grid_ctrl, 'Text', 'Tasa Recuperacion (\gamma):');
    app.ef_gamma = uieditfield(grid_ctrl, 'numeric', 'Value', 0.44);

    % 11. Control de Intervencion
    uilabel(grid_ctrl, 'Text', 'Inicio Intervencion (t_int):');
    app.ef_tint = uieditfield(grid_ctrl, 'numeric', 'Value', 3);
    app.ef_tint.ValueChangedFcn = @(~, ~) callback_intervention_slider(app);

    uilabel(grid_ctrl, 'Text', 'Reduccion \beta (%):');
    app.sld_alpha = uislider(grid_ctrl, 'Limits', [0, 80], 'Value', 0);
    % BUG-01 Resuelto: callbacks ValueChanged y ValueChanging en tiempo real
    app.sld_alpha.ValueChangedFcn = @(~, ~) callback_intervention_slider(app);
    app.sld_alpha.ValueChangingFcn = @(~, event) callback_intervention_changing(app, event);

    % 12. Boton de Simulacion Principal
    app.btn_run = uibutton(grid_ctrl, 'push', ...
        'Text', 'EJECUTAR SIMULACION RK4', ...
        'FontWeight', 'bold', 'FontSize', 12, ...
        'BackgroundColor', [0.18, 0.60, 0.32], 'FontColor', [1, 1, 1]);
    app.btn_run.Layout.Column = [1, 2];

    % 13. Botones de Exportacion (BUG-02 Resuelto)
    app.btn_export_csv = uibutton(grid_ctrl, 'push', ...
        'Text', 'Exportar Tabla CSV...', ...
        'BackgroundColor', [0.92, 0.94, 0.96]);
    app.btn_export_png = uibutton(grid_ctrl, 'push', ...
        'Text', 'Exportar Grafica (300 DPI)...', ...
        'BackgroundColor', [0.92, 0.94, 0.96]);

    % -------------------------------------------------------------
    % PANEL DERECHO: VISUALIZACION CIENTIFICA Y KPIS
    % -------------------------------------------------------------
    pnl_view = uipanel(grid_main, 'Title', 'RESULTADOS NUMERICOS Y VISUALIZACION CIENTIFICA', ...
                       'FontWeight', 'bold', 'FontSize', 11, ...
                       'BackgroundColor', [1, 1, 1]);
    grid_view = uigridlayout(pnl_view, [2, 1]);
    grid_view.RowHeight = {'1x', 145};

    % Ejes principales
    app.ax = uiaxes(grid_view);
    app.ax.Box = 'on';
    app.ax.XGrid = 'on';
    app.ax.YGrid = 'on';
    app.ax.FontSize = 10;
    title(app.ax, 'Dinamica Epidemiologica SIR: Datos Clinicos vs Simulacion RK4', 'FontSize', 12, 'FontWeight', 'bold');
    xlabel(app.ax, 'Tiempo transcurrido (dias)', 'FontSize', 10);
    ylabel(app.ax, 'Numero de Individuos', 'FontSize', 10);

    % Subpanel de Indicadores Clave (KPIs)
    pnl_metrics = uipanel(grid_view, 'Title', 'Indicadores Clave de Desempeno (KPIs en Tiempo Real)', ...
                          'FontWeight', 'bold', 'FontSize', 10, ...
                          'BackgroundColor', [0.97, 0.98, 1]);
    grid_kpi = uigridlayout(pnl_metrics, [2, 4]);
    grid_kpi.RowHeight = {32, 32};
    grid_kpi.ColumnWidth = {'1.1x', '1.1x', '1.1x', '1.1x'};

    app.lbl_r0 = uilabel(grid_kpi, 'Text', 'R0: 3.77', 'FontSize', 11, 'FontWeight', 'bold');
    app.lbl_peak_I = uilabel(grid_kpi, 'Text', 'Pico I(t): -- ind.', 'FontSize', 11);
    app.lbl_peak_t = uilabel(grid_kpi, 'Text', 'Dia del Pico: -- d', 'FontSize', 11);
    app.lbl_avoided = uilabel(grid_kpi, 'Text', 'Casos Evitados: 0.0%', 'FontSize', 11, 'FontColor', [0.1, 0.5, 0.2]);

    app.lbl_conserv = uilabel(grid_kpi, 'Text', 'Conservacion: |err| < 1e-12', 'FontSize', 10);
    app.lbl_rmse = uilabel(grid_kpi, 'Text', 'RMSE Clinico: --', 'FontSize', 10);
    app.lbl_solver = uilabel(grid_kpi, 'Text', 'Solver: Gauss c/ Pivote', 'FontSize', 10);
    app.lbl_status = uilabel(grid_kpi, 'Text', 'Estado: Listo (v1.0-release)', 'FontSize', 10, 'FontColor', [0, 0.5, 0]);

    % Asignar Callbacks principales
    app.btn_calibrate.ButtonPushedFcn  = @(~, ~) callback_calibrate(app);
    app.btn_run.ButtonPushedFcn        = @(~, ~) callback_run(app);
    app.btn_export_csv.ButtonPushedFcn = @(~, ~) callback_export_csv(app);
    app.btn_export_png.ButtonPushedFcn = @(~, ~) callback_export_png(app);

    % Carga inicial de datos y ejecucion automatica inicial
    load_selected_dataset(app);
    callback_run(app);

    % Si se solicito exportacion automatica de captura
    if ~isempty(auto_export_path)
        drawnow;
        exportapp(app.fig, auto_export_path);
        fprintf('[GUI v1.0] Captura exportada con exito en: %s\n', auto_export_path);
        if strcmp(fig_visible, 'off')
            delete(app.fig);
        end
    end
end

% -------------------------------------------------------------
% LOGICA Y CALLBACKS DE LA APLICACION
% -------------------------------------------------------------

function callback_dataset_changed(app)
    if app.dd_dataset.Value == 4
        % Archivo externo personalizado
        [f, p] = uigetfile('*.csv', 'Seleccionar dataset CSV');
        if isequal(f, 0)
            app.dd_dataset.Value = 1;
            load_selected_dataset(app);
            return;
        end
        custom_path = fullfile(p, f);
        load_dataset_from_file(app, custom_path);
    else
        load_selected_dataset(app);
    end
    callback_run(app);
end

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
        load_dataset_from_file(app, fpath);
    end
end

function load_dataset_from_file(app, fpath)
    raw = readtable(fpath);

    % Mapeo flexible de tiempo
    if ismember('day', raw.Properties.VariableNames)
        app.data.t_raw = raw.day;
    elseif ismember('dia', raw.Properties.VariableNames)
        app.data.t_raw = raw.dia;
    else
        app.data.t_raw = (0:height(raw)-1)';
    end

    % Mapeo flexible de infectados
    if ismember('in_bed', raw.Properties.VariableNames)
        app.data.I_raw = raw.in_bed;
    elseif ismember('I_missing', raw.Properties.VariableNames)
        app.data.I_raw = raw.I_missing;
    elseif ismember('I_true', raw.Properties.VariableNames)
        app.data.I_raw = raw.I_true;
    elseif ismember('infectados_activos', raw.Properties.VariableNames)
        app.data.I_raw = raw.infectados_activos;
    else
        app.data.I_raw = raw{:, 2};
    end

    % Mapeo flexible de recuperados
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
    app.data.I_interp = [];
    app.data.R_interp = [];
end

function callback_calibrate(app)
    % Validacion preventiva (BUG-03)
    if isempty(app.data.t_raw) || isempty(app.data.I_raw)
        uialert(app.fig, 'No se ha cargado ningun dataset para calibrar.', ...
                'Error de Datos', 'Icon', 'warning');
        return;
    end

    t = app.data.t_raw;
    I = app.data.I_raw;
    R = app.data.R_raw;
    N = app.ef_N.Value;

    if N <= 0
        uialert(app.fig, 'La poblacion N debe ser un entero positivo.', ...
                'Parametro Invalido', 'Icon', 'error');
        return;
    end

    % Reconstruccion si hay datos faltantes (20% vacios)
    valid = ~isnan(I);
    if any(~valid)
        if sum(valid) < 3
            uialert(app.fig, 'Se requieren al menos 3 puntos clinicos validos para interpolar.', ...
                    'Error de Interpolacion', 'Icon', 'error');
            return;
        end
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

    solver_choice = app.dd_solver.Value;
    try
        [b, g, r0, stats] = calibrate_sir_lsq(t, I_recon, R_recon, N, solver_choice);
    catch ME
        uialert(app.fig, sprintf('Error en calibracion: %s', ME.message), ...
                'Error Numerico', 'Icon', 'error');
        return;
    end

    app.ef_beta.Value = round(b, 4);
    app.ef_gamma.Value = round(g, 4);
    app.lbl_r0.Text = sprintf('R0: %.2f (Calibrado)', r0);
    app.lbl_solver.Text = sprintf('Solver: %s (cond=%.1e)', solver_choice, stats.cond_number);
    app.lbl_status.Text = 'Estado: Calibracion completada con exito.';

    % Actualizar grafica automaticamente
    callback_run(app);
end

function callback_intervention_slider(app)
    % BUG-01 Resuelto: Actualizar en vivo cuando el slider se suelta o cambia
    callback_run(app);
end

function callback_intervention_changing(app, event)
    % BUG-01 Resuelto: Actualizar en vivo dinamicamente mientras se arrastra el slider
    alpha_pct = event.Value;
    t_int = app.ef_tint.Value;
    run_simulation_core(app, alpha_pct, t_int);
end

function callback_run(app)
    alpha_pct = app.sld_alpha.Value;
    t_int = app.ef_tint.Value;
    run_simulation_core(app, alpha_pct, t_int);
end

function run_simulation_core(app, alpha_pct, t_int)
    % Validacion exhaustiva de entradas (BUG-03 Resuelto)
    N = app.ef_N.Value;
    I0 = app.ef_I0.Value;
    h = app.ef_h.Value;
    T = app.ef_T.Value;
    beta = app.ef_beta.Value;
    gamma = app.ef_gamma.Value;

    if N <= 0 || I0 <= 0 || I0 >= N
        if isvalid(app.fig) && strcmp(app.fig.Visible, 'on')
            uialert(app.fig, 'Poblacion N e infectados iniciales I0 deben ser > 0 con I0 < N.', ...
                    'Error de Parametros', 'Icon', 'error');
        end
        return;
    end

    if h <= 0 || T <= 0 || h >= T
        if isvalid(app.fig) && strcmp(app.fig.Visible, 'on')
            uialert(app.fig, 'El paso de integracion h y el horizonte T deben ser > 0 con h < T.', ...
                    'Error de Discretizacion', 'Icon', 'error');
        end
        return;
    end

    if beta < 0 || gamma <= 0
        if isvalid(app.fig) && strcmp(app.fig.Visible, 'on')
            uialert(app.fig, 'Los parametros beta y gamma deben ser estrictamente positivos.', ...
                    'Parametros Epidemiologicos', 'Icon', 'error');
        end
        return;
    end

    alpha = 1.0 - (alpha_pct / 100.0);
    t_span = [0, T];
    model_type = app.dd_model.Value;

    % Configuracion de parametros para ODE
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
        I_curve = Y_sim(:, 2);
    else
        params.sigma = 0.5; % Periodo de latencia promedio de 2 dias (sigma = 1/2)
        E0 = max(1, round(I0 * 1.5));
        S0 = N - I0 - E0;
        R0 = 0;
        y0 = [S0; E0; I0; R0];
        [t_sim, Y_sim] = rk4_solver(@(t, y) seir_ode(t, y, params), t_span, y0, h);
        I_curve = Y_sim(:, 3);
    end

    app.sim.t = t_sim;
    app.sim.Y = Y_sim;

    % Simulacion base de referencia (sin intervencion) para calcular casos evitados
    if alpha_pct > 0
        params_base = params;
        params_base.alpha = 1.0;
        if strcmp(model_type, 'sir')
            [~, Y_base] = rk4_solver(@(t, y) sir_ode(t, y, params_base), t_span, y0, h);
            I_base = Y_base(:, 2);
        else
            [~, Y_base] = rk4_solver(@(t, y) seir_ode(t, y, params_base), t_span, y0, h);
            I_base = Y_base(:, 3);
        end
        max_I_base = max(I_base);
    else
        max_I_base = max(I_curve);
    end

    % Renderizado cientifico en app.ax
    cla(app.ax);
    hold(app.ax, 'on');

    if strcmp(model_type, 'sir')
        plot(app.ax, t_sim, Y_sim(:, 1), 'b-', 'LineWidth', 1.8, 'DisplayName', 'Susceptibles S(t)');
        plot(app.ax, t_sim, Y_sim(:, 2), 'r-', 'LineWidth', 2.2, 'DisplayName', 'Infectados I(t) RK4');
        plot(app.ax, t_sim, Y_sim(:, 3), 'g-', 'LineWidth', 1.8, 'DisplayName', 'Recuperados R(t)');
    else
        plot(app.ax, t_sim, Y_sim(:, 1), 'b-', 'LineWidth', 1.8, 'DisplayName', 'Susceptibles S(t)');
        plot(app.ax, t_sim, Y_sim(:, 2), 'm--', 'LineWidth', 1.6, 'DisplayName', 'Expuestos E(t)');
        plot(app.ax, t_sim, Y_sim(:, 3), 'r-', 'LineWidth', 2.2, 'DisplayName', 'Infectados I(t)');
        plot(app.ax, t_sim, Y_sim(:, 4), 'g-', 'LineWidth', 1.8, 'DisplayName', 'Recuperados R(t)');
    end

    % Si hay intervencion activa, trazar tambien la curva base sin intervencion para contraste
    if alpha_pct > 0
        plot(app.ax, t_sim, I_base, 'Color', [0.7, 0.7, 0.7], 'LineStyle', ':', ...
             'LineWidth', 1.5, 'DisplayName', 'Infectados Sin Control');
        xline(app.ax, t_int, 'k--', 'LineWidth', 1.4, ...
              'DisplayName', sprintf('Intervencion (t=%.1fd, -%.0f%%)', t_int, alpha_pct));
    end

    % Graficar datos clinicos observados y puntos reconstruidos
    t_raw = app.data.t_raw;
    I_raw = app.data.I_raw;
    if ~isempty(t_raw)
        valid = ~isnan(I_raw);
        plot(app.ax, t_raw(valid), I_raw(valid), 'ko', 'MarkerFaceColor', [0.2, 0.2, 0.2], ...
             'MarkerSize', 6, 'DisplayName', 'Datos Clinicos Reales');
        if any(~valid)
            % Calcular interpolacion si no esta precalculada
            if isempty(app.data.I_interp)
                if strcmp(app.dd_interp.Value, 'spline')
                    app.data.I_interp = cubic_spline_interp(t_raw(valid), I_raw(valid), t_raw);
                else
                    app.data.I_interp = lagrange_interp(t_raw(valid), I_raw(valid), t_raw);
                end
            end
            plot(app.ax, t_raw(~valid), app.data.I_interp(~valid), 's', ...
                 'MarkerEdgeColor', [0.8, 0.2, 0.2], 'MarkerFaceColor', [1, 0.8, 0.8], ...
                 'MarkerSize', 8, 'LineWidth', 1.5, 'DisplayName', 'Puntos Interpolados (20% vacios)');
        end
    end

    hold(app.ax, 'off');
    legend(app.ax, 'Location', 'northeast', 'FontSize', 8.5);

    % Calculo y actualizacion de KPIs
    [max_I, idx_max] = max(I_curve);
    t_peak = t_sim(idx_max);
    conserv_err = max(abs(sum(Y_sim, 2) - N));
    pct_avoided = max(0, ((max_I_base - max_I) / max_I_base) * 100.0);

    app.lbl_r0.Text = sprintf('R0: %.2f', beta / gamma);
    app.lbl_peak_I.Text = sprintf('Pico I(t): %.1f ind.', max_I);
    app.lbl_peak_t.Text = sprintf('Dia del Pico: %.2f d', t_peak);
    app.lbl_avoided.Text = sprintf('Casos Evitados: %.1f%%', pct_avoided);
    app.lbl_conserv.Text = sprintf('Conservacion: |err| = %.2e', conserv_err);

    % Evaluacion de RMSE clinico
    if ~isempty(t_raw)
        valid = ~isnan(I_raw);
        if any(valid)
            t_obs = t_raw(valid);
            I_obs = I_raw(valid);
            I_sim_at_obs = zeros(size(t_obs));
            for io = 1:length(t_obs)
                [~, min_idx] = min(abs(t_sim - t_obs(io)));
                I_sim_at_obs(io) = I_curve(min_idx);
            end
            rmse_val = sqrt(mean((I_sim_at_obs - I_obs).^2));
            app.lbl_rmse.Text = sprintf('RMSE Clinico: %.2f', rmse_val);
        end
    end

    app.lbl_status.Text = 'Estado: Simulacion completada con exito (v1.0).';
end

function callback_export_csv(app)
    % BUG-02 Resuelto: Selector grafico nativo de guardado
    if isempty(app.sim.t)
        uialert(app.fig, 'Ejecute una simulacion antes de exportar los datos.', ...
                'Sin Datos', 'Icon', 'warning');
        return;
    end

    [file, path] = uiputfile('simulacion_rk4_resultados.csv', 'Guardar Simulacion en CSV');
    if isequal(file, 0)
        return;
    end
    out_file = fullfile(path, file);

    if size(app.sim.Y, 2) == 4
        T_out = table(app.sim.t, app.sim.Y(:, 1), app.sim.Y(:, 2), app.sim.Y(:, 3), app.sim.Y(:, 4), ...
                      'VariableNames', {'Tiempo_dias', 'S_Susceptibles', 'E_Expuestos', 'I_Infectados', 'R_Recuperados'});
    else
        T_out = table(app.sim.t, app.sim.Y(:, 1), app.sim.Y(:, 2), app.sim.Y(:, 3), ...
                      'VariableNames', {'Tiempo_dias', 'S_Susceptibles', 'I_Infectados', 'R_Recuperados'});
    end

    writetable(T_out, out_file);
    app.lbl_status.Text = sprintf('Exportado CSV: %s', file);
    uialert(app.fig, sprintf('Tabla exportada exitosamente en:\n%s', out_file), ...
            'Exportacion Exitosa', 'Icon', 'success');
end

function callback_export_png(app)
    % BUG-02 Resuelto: Exportacion grafica de alta resolucion a 300 DPI
    if isempty(app.sim.t)
        uialert(app.fig, 'Ejecute una simulacion antes de exportar la grafica.', ...
                'Sin Grafica', 'Icon', 'warning');
        return;
    end

    [file, path] = uiputfile('grafica_simulacion_300dpi.png', 'Guardar Grafica PNG (300 DPI)');
    if isequal(file, 0)
        return;
    end
    out_file = fullfile(path, file);

    try
        exportgraphics(app.ax, out_file, 'Resolution', 300);
        app.lbl_status.Text = sprintf('Exportada grafica: %s', file);
        uialert(app.fig, sprintf('Grafica exportada a 300 DPI en:\n%s', out_file), ...
                'Exportacion Exitosa', 'Icon', 'success');
    catch ME
        uialert(app.fig, sprintf('Error al exportar grafica: %s', ME.message), ...
                'Error de Exportacion', 'Icon', 'error');
    end
end

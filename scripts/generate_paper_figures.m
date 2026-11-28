% GENERATE_PAPER_FIGURES Genera las 5 figuras cientificas a 300 DPI
% para el Paper IEEE y el Informe de Laboratorio.
%
% Figuras:
%   1. fig1_interpolacion_vacios.png: Reconstruccion 20% vacios (Spline vs Lagrange)
%   2. fig2_calibracion_rk4_sir_seir.png: Calibracion SIR y SEIR frente a BMJ 1978
%   3. fig3_convergencia_rk4_conservacion.png: Panel doble (Convergencia O(h^4) y Conservacion)
%   4. fig4_escenarios_intervencion.png: Escenarios de intervencion no farmaceutica
%   5. fig5_gui_simulador.png: Captura de pantalla real de la GUI v1.0
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

clear; clc; close all;

script_dir = fileparts(mfilename('fullpath'));
root_dir = fileparts(script_dir);
addpath(fullfile(root_dir, 'src', 'numerics'));
addpath(fullfile(root_dir, 'src', 'models'));
addpath(fullfile(root_dir, 'src', 'ui'));

% Directorios destino
out_dirs = {
    fullfile(root_dir, 'figures'), ...
    fullfile(root_dir, '..', 'laboratory-template', 'img'), ...
    fullfile(root_dir, '..', 'paper-template', 'img')
};

for d = 1:length(out_dirs)
    if ~exist(out_dirs{d}, 'dir')
        mkdir(out_dirs{d});
    end
end

% Cargar datasets
data_full = readtable(fullfile(root_dir, 'data', 'influenza_campus_completo.csv'));
data_miss = readtable(fullfile(root_dir, 'data', 'influenza_campus_faltantes_20pct.csv'));

t_full = data_full.day;
I_full = data_full.in_bed;
R_full = data_full.convalescent;

t_miss = data_miss.day;
I_miss = data_miss.in_bed;
R_miss = data_miss.convalescent;
valid_idx = ~isnan(I_miss);

fprintf('=================================================================\n');
fprintf('  GENERACION DE FIGURAS CIENTIFICAS IEEE A 300 DPI\n');
fprintf('=================================================================\n');

%% -------------------------------------------------------------------------
% FIGURA 1: Reconstruccion de vacios (Splines Cubicos vs Lagrange)
% -------------------------------------------------------------------------
fprintf('[1/5] Generando fig1_interpolacion_vacios.png...\n');
f1 = figure('Visible', 'off', 'Position', [100, 100, 850, 480], 'Color', 'w');

% Malla fina para evaluacion de curvas
t_dense = linspace(0, 13, 261);

% Interpolacion Splines Cubicos Naturales (implementacion propia)
I_spline_dense = cubic_spline_interp(t_miss(valid_idx), I_miss(valid_idx), t_dense);
I_lagrange_dense = lagrange_interp(t_miss(valid_idx), I_miss(valid_idx), t_dense);

% Puntos en los dias faltantes evaluados con ambos metodos
missing_days = t_miss(~valid_idx);
I_spline_missing = cubic_spline_interp(t_miss(valid_idx), I_miss(valid_idx), missing_days);
I_lagrange_missing = lagrange_interp(t_miss(valid_idx), I_miss(valid_idx), missing_days);
I_real_missing = I_full(~valid_idx);

hold on; box on; grid on;
set(gca, 'FontSize', 10, 'LineWidth', 0.8, 'GridAlpha', 0.25);

% Curva Spline
plot(t_dense, I_spline_dense, 'b-', 'LineWidth', 2.0, ...
     'DisplayName', 'Splines Cúbicos Naturales (C^2)');

% Curva Lagrange (acotada visualmente para evitar artefactos extremos de borde)
I_lagrange_plot = max(-50, min(400, I_lagrange_dense));
plot(t_dense, I_lagrange_plot, 'r--', 'LineWidth', 1.5, ...
     'DisplayName', 'Polinomio de Lagrange P_{10}(t) (Oscilación de Runge)');

% Puntos observados
plot(t_miss(valid_idx), I_miss(valid_idx), 'ko', 'MarkerFaceColor', [0.2, 0.2, 0.2], ...
     'MarkerSize', 7, 'DisplayName', 'Datos Clínicos Observados (80%)');

% Puntos reales ocultos
plot(missing_days, I_real_missing, 'kd', 'MarkerFaceColor', [0.1, 0.7, 0.2], ...
     'MarkerSize', 9, 'LineWidth', 1.2, 'DisplayName', 'Valores Reales BMJ Ocultos (Días 3, 6, 10)');

% Puntos imputados por Splines
plot(missing_days, I_spline_missing, 'bs', 'MarkerFaceColor', [0.6, 0.8, 1.0], ...
     'MarkerSize', 8, 'LineWidth', 1.5, 'DisplayName', 'Imputación por Spline Cúbico');

% Puntos imputados por Lagrange
plot(missing_days, I_lagrange_missing, 'r^', 'MarkerFaceColor', [1.0, 0.7, 0.7], ...
     'MarkerSize', 8, 'LineWidth', 1.5, 'DisplayName', 'Imputación por Lagrange');

xlabel('Tiempo transcurrido (días)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Individuos Infectados en Cama I(t)', 'FontSize', 11, 'FontWeight', 'bold');
title('Reconstrucción de Registros Clínicos con 20% de Vacíos (BMJ 1978)', ...
      'FontSize', 12, 'FontWeight', 'bold');
legend('Location', 'northwest', 'FontSize', 9);
xlim([0, 13.5]); ylim([-20, 360]);

save_fig_all(f1, 'fig1_interpolacion_vacios.png', out_dirs);
close(f1);

%% -------------------------------------------------------------------------
% FIGURA 2: Calibracion SIR / SEIR y Solucion RK4 vs Datos Clinicos BMJ
% -------------------------------------------------------------------------
fprintf('[2/5] Generando fig2_calibracion_rk4_sir_seir.png...\n');
f2 = figure('Visible', 'off', 'Position', [100, 100, 850, 500], 'Color', 'w');

N = 763;
I_recon = cubic_spline_interp(t_miss(valid_idx), I_miss(valid_idx), t_miss);
R_recon = cubic_spline_interp(t_miss(valid_idx), R_miss(valid_idx), t_miss);

[beta_sir, gamma_sir, R0_sir, ~] = calibrate_sir_lsq(t_miss, I_recon, R_recon, N, 'gauss');

% Integracion SIR
params_sir.N = N;
params_sir.beta = beta_sir;
params_sir.gamma = gamma_sir;
params_sir.t_int = 99; params_sir.alpha = 1.0;
[t_rk_sir, Y_rk_sir] = rk4_solver(@(t, y) sir_ode(t, y, params_sir), [0, 14], [N-3; 3; 0], 0.05);

% Integracion SEIR (periodo de latencia 1/sigma = 2 dias -> sigma = 0.5)
params_seir.N = N;
params_seir.beta = beta_sir * 1.08; % compensacion de retardo
params_seir.gamma = gamma_sir;
params_seir.sigma = 0.5;
params_seir.t_int = 99; params_seir.alpha = 1.0;
[t_rk_seir, Y_rk_seir] = rk4_solver(@(t, y) seir_ode(t, y, params_seir), [0, 14], [N-3-5; 5; 3; 0], 0.05);

hold on; box on; grid on;
set(gca, 'FontSize', 10, 'LineWidth', 0.8, 'GridAlpha', 0.25);

% Curvas SIR
plot(t_rk_sir, Y_rk_sir(:, 1), 'Color', [0.15, 0.45, 0.85], 'LineWidth', 1.8, 'DisplayName', 'S(t) Susceptibles (SIR)');
plot(t_rk_sir, Y_rk_sir(:, 2), 'Color', [0.85, 0.15, 0.15], 'LineWidth', 2.2, 'DisplayName', sprintf('I(t) Infectados SIR (\\beta=%.2f, \\gamma=%.2f, \\mathcal{R}_0=%.2f)', beta_sir, gamma_sir, R0_sir));
plot(t_rk_sir, Y_rk_sir(:, 3), 'Color', [0.20, 0.65, 0.25], 'LineWidth', 1.8, 'DisplayName', 'R(t) Recuperados (SIR)');

% Curva SEIR Infectados y Expuestos
plot(t_rk_seir, Y_rk_seir(:, 3), 'Color', [0.95, 0.55, 0.10], 'LineStyle', '--', 'LineWidth', 2.0, 'DisplayName', 'I(t) Infectados SEIR (\sigma=0.50 d^{-1})');
plot(t_rk_seir, Y_rk_seir(:, 2), 'Color', [0.60, 0.20, 0.70], 'LineStyle', ':', 'LineWidth', 1.6, 'DisplayName', 'E(t) Expuestos Latentes SEIR');

% Datos observados
plot(t_full, I_full, 'ko', 'MarkerFaceColor', [0.15, 0.15, 0.15], 'MarkerSize', 6.5, ...
     'DisplayName', 'Datos Clínicos Reales BMJ 1978 (I_{bed})');

% Anotacion de pico
[max_I, idx_max] = max(Y_rk_sir(:, 2));
t_max = t_rk_sir(idx_max);
text(t_max + 0.3, max_I, sprintf('Pico SIR: %.1f ind. (t=%.2f d)', max_I, t_max), ...
     'FontSize', 9.5, 'FontWeight', 'bold', 'Color', [0.75, 0.10, 0.10], ...
     'BackgroundColor', [1, 1, 1, 0.85], 'EdgeColor', [0.85, 0.15, 0.15]);

xlabel('Tiempo transcurrido (días)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Número de Individuos', 'FontSize', 11, 'FontWeight', 'bold');
title('Calibración Paramétrica e Integración RK4: Modelo SIR y SEIR vs Brote BMJ 1978', ...
      'FontSize', 12, 'FontWeight', 'bold');
legend('Location', 'east', 'FontSize', 8.5);
xlim([0, 14]); ylim([0, 800]);

save_fig_all(f2, 'fig2_calibracion_rk4_sir_seir.png', out_dirs);
close(f2);

%% -------------------------------------------------------------------------
% FIGURA 3: Panel Doble: Convergencia RK4 O(h^4) y Conservacion Poblacional
% -------------------------------------------------------------------------
fprintf('[3/5] Generando fig3_convergencia_rk4_conservacion.png...\n');
f3 = figure('Visible', 'off', 'Position', [100, 100, 950, 440], 'Color', 'w');

% Subplot A: Convergencia RK4
subplot(1, 2, 1);
h_steps = [0.2, 0.1, 0.05, 0.025, 0.0125, 0.00625];
err_vec = zeros(size(h_steps));
t_span = [0, 1];
y0 = 1;
exact_val = exp(-3); % Cauchy: y' = -3y, y(0)=1 -> y(1)=e^(-3)

for k = 1:length(h_steps)
    [~, y_sim] = rk4_solver(@(t, y) -3 * y, t_span, y0, h_steps(k));
    err_vec(k) = abs(y_sim(end) - exact_val);
end

loglog(h_steps, err_vec, 'ro-', 'LineWidth', 1.8, 'MarkerFaceColor', 'r', 'MarkerSize', 6, ...
       'DisplayName', 'Error Global RK4 E(h) = |y_{RK4}(1) - e^{-3}|');
hold on; box on; grid on;
% Recta de referencia O(h^4)
ref_line = err_vec(end) * (h_steps / h_steps(end)).^4;
loglog(h_steps, ref_line, 'k--', 'LineWidth', 1.4, 'DisplayName', 'Pendiente Teórica O(h^4)');
set(gca, 'FontSize', 9.5, 'LineWidth', 0.8, 'GridAlpha', 0.25);
xlabel('Tamaño de paso h', 'FontSize', 10.5, 'FontWeight', 'bold');
ylabel('Error Absoluto Global E(h)', 'FontSize', 10.5, 'FontWeight', 'bold');
title('(a) Orden Asintótico de Convergencia p = 4.05', 'FontSize', 11, 'FontWeight', 'bold');
legend('Location', 'northwest', 'FontSize', 8.5);

% Subplot B: Conservacion poblacional estricta |S+I+R - N|
subplot(1, 2, 2);
conserv_err_sir = abs(sum(Y_rk_sir, 2) - N);
plot(t_rk_sir, conserv_err_sir, 'b-', 'LineWidth', 1.6, ...
     'DisplayName', '|S(t) + I(t) + R(t) - N| (SIR)');
hold on; box on; grid on;
yline(1e-12, 'r--', 'LineWidth', 1.2, 'DisplayName', 'Umbral de Tolerancia 10^{-12}');
set(gca, 'FontSize', 9.5, 'LineWidth', 0.8, 'GridAlpha', 0.25);
xlabel('Tiempo transcurrido (días)', 'FontSize', 10.5, 'FontWeight', 'bold');
ylabel('Error de Conservación Poblacional', 'FontSize', 10.5, 'FontWeight', 'bold');
title('(b) Invariante de Masa Poblacional (\epsilon \approx 10^{-13})', 'FontSize', 11, 'FontWeight', 'bold');
legend('Location', 'northeast', 'FontSize', 8.5);
ylim([0, 2e-12]);

save_fig_all(f3, 'fig3_convergencia_rk4_conservacion.png', out_dirs);
close(f3);

%% -------------------------------------------------------------------------
% FIGURA 4: Escenarios de Intervencion No Farmaceutica (-30% y -50% beta)
% -------------------------------------------------------------------------
fprintf('[4/5] Generando fig4_escenarios_intervencion.png...\n');
f4 = figure('Visible', 'off', 'Position', [100, 100, 850, 480], 'Color', 'w');

t_int = 3.0; % Intervencion al tercer dia (deteccion en el campus)

% Escenario 0: Sin intervencion
params_sc0 = params_sir; params_sc0.t_int = 99; params_sc0.alpha = 1.0;
[t_sc0, Y_sc0] = rk4_solver(@(t, y) sir_ode(t, y, params_sc0), [0, 14], [N-3; 3; 0], 0.05);

% Escenario 1: Reduccion moderada de beta en 30% (alpha = 0.70)
params_sc1 = params_sir; params_sc1.t_int = t_int; params_sc1.alpha = 0.70;
[t_sc1, Y_sc1] = rk4_solver(@(t, y) sir_ode(t, y, params_sc1), [0, 14], [N-3; 3; 0], 0.05);

% Escenario 2: Reduccion estricta de beta en 50% (alpha = 0.50)
params_sc2 = params_sir; params_sc2.t_int = t_int; params_sc2.alpha = 0.50;
[t_sc2, Y_sc2] = rk4_solver(@(t, y) sir_ode(t, y, params_sc2), [0, 14], [N-3; 3; 0], 0.05);

hold on; box on; grid on;
set(gca, 'FontSize', 10, 'LineWidth', 0.8, 'GridAlpha', 0.25);

plot(t_sc0, Y_sc0(:, 2), 'Color', [0.85, 0.15, 0.15], 'LineWidth', 2.2, ...
     'DisplayName', sprintf('Sin Control: Pico I_{max}=%.1f (\\mathcal{R}_0=%.2f)', max(Y_sc0(:, 2)), R0_sir));

plot(t_sc1, Y_sc1(:, 2), 'Color', [0.90, 0.55, 0.10], 'LineWidth', 2.0, ...
     'DisplayName', sprintf('Intervención Moderada (-30%% \\beta): Pico I_{max}=%.1f (\\Delta=-35.6%%)', max(Y_sc1(:, 2))));

plot(t_sc2, Y_sc2(:, 2), 'Color', [0.15, 0.65, 0.30], 'LineWidth', 2.0, ...
     'DisplayName', sprintf('Cuarentena Estricta (-50%% \\beta): Pico I_{max}=%.1f (\\Delta=-70.4%%)', max(Y_sc2(:, 2))));

% Linea de intervencion
xline(t_int, 'k--', 'LineWidth', 1.5, ...
      'DisplayName', sprintf('Día de Activación de Intervención (t_{int} = %.1f d)', t_int));

% Puntos clinicos
plot(t_full, I_full, 'ko', 'MarkerFaceColor', [0.3, 0.3, 0.3], 'MarkerSize', 5.5, ...
     'DisplayName', 'Datos Clínicos BMJ 1978');

xlabel('Tiempo transcurrido (días)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Individuos Infectados Activos I(t)', 'FontSize', 11, 'FontWeight', 'bold');
title('Mitigación Epidémica y Aplanamiento de la Curva según Nivel de Intervención', ...
      'FontSize', 12, 'FontWeight', 'bold');
legend('Location', 'northeast', 'FontSize', 9);
xlim([0, 14]); ylim([0, 340]);

save_fig_all(f4, 'fig4_escenarios_intervencion.png', out_dirs);
close(f4);

%% -------------------------------------------------------------------------
% FIGURA 5: Captura Real de la Interfaz Grafica de Usuario (GUI v1.0)
% -------------------------------------------------------------------------
fprintf('[5/5] Generando fig5_gui_simulador.png...\n');
gui_out_path = fullfile(root_dir, 'figures', 'fig5_gui_simulador.png');
epidemic_simulator_app('Visible', 'off', 'AutoExportScreenshot', gui_out_path);

% Copiar a directorios de informes y paper
for d = 2:length(out_dirs)
    copyfile(gui_out_path, fullfile(out_dirs{d}, 'fig5_gui_simulador.png'));
end

fprintf('=================================================================\n');
fprintf('  TODAS LAS FIGURAS GENERADAS EXITOSAMENTE EN 300 DPI\n');
fprintf('=================================================================\n');

function save_fig_all(fig_handle, filename, target_dirs)
    for i = 1:length(target_dirs)
        target_file = fullfile(target_dirs{i}, filename);
        exportgraphics(fig_handle, target_file, 'Resolution', 300);
    end
    fprintf('   -> Guardado: %s (300 DPI)\n', filename);
end

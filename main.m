function main(mode, varargin)
% MAIN Punto de entrada principal del Simulador Epidemiologico SIR/SEIR (v1.0-release).
%
% Sintaxis:
%   main()                  - Inicia la interfaz grafica interactiva (GUI).
%   main('gui', ...)        - Inicia la GUI pasando parametros opcionales.
%   main('cli')             - Ejecuta una corrida demostrativa completa por consola.
%   main('test')            - Ejecuta la bateria completa de pruebas QA.
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

    if nargin < 1 || isempty(mode)
        mode = 'gui';
    end

    root_dir = fileparts(mfilename('fullpath'));
    addpath(fullfile(root_dir, 'src', 'numerics'));
    addpath(fullfile(root_dir, 'src', 'models'));
    addpath(fullfile(root_dir, 'src', 'ui'));
    addpath(fullfile(root_dir, 'tests'));

    fprintf('=================================================================\n');
    fprintf('  SIMULADOR EPIDEMIOLOGICO COMPARTIMENTAL (SIR / SEIR)\n');
    fprintf('  Metodos Numericos — UNSA EPIS (Version A / Trabajo Final)\n');
    fprintf('=================================================================\n');

    switch lower(mode)
        case 'gui'
            fprintf('[INFO] Lanzando interfaz grafica uifigure (v1.0)...\n');
            epidemic_simulator_app(varargin{:});
        case 'cli'
            fprintf('[INFO] Ejecutando pipeline en modo CLI...\n');
            run_cli_pipeline(root_dir);
        case 'test'
            fprintf('[INFO] Ejecutando bateria de pruebas QA...\n');
            run_all_tests();
        otherwise
            error('Modo no reconocido. Use "gui", "cli" o "test".');
    end
end

function run_cli_pipeline(root_dir)
    data_path = fullfile(root_dir, 'data', 'influenza_campus_faltantes_20pct.csv');
    T = readtable(data_path);

    if ismember('day', T.Properties.VariableNames)
        t = T.day;
    else
        t = T.dia;
    end

    if ismember('in_bed', T.Properties.VariableNames)
        I = T.in_bed;
    else
        I = T.infectados_activos;
    end

    if ismember('convalescent', T.Properties.VariableNames)
        R = T.convalescent;
    elseif ismember('recuperados', T.Properties.VariableNames)
        R = T.recuperados;
    else
        R = zeros(size(I));
    end

    N = 763;

    fprintf('1. Dataset cargado: %d dias. Vacios detectados: %d.\n', length(t), sum(isnan(I)));

    % Reconstruccion
    valid = ~isnan(I);
    I_recon = cubic_spline_interp(t(valid), I(valid), t);
    R_recon = cubic_spline_interp(t(valid), R(valid), t);
    fprintf('2. Reconstruccion por Splines Cubicos Naturales finalizada.\n');

    % Calibracion LSQ
    [beta, gamma, R0, stats] = calibrate_sir_lsq(t, I_recon, R_recon, N, 'gauss');
    fprintf('3. Calibracion LSQ: beta = %.4f, gamma = %.4f, R0 = %.2f (cond(A) = %.2e)\n', ...
            beta, gamma, R0, stats.cond_number);

    % RK4 Integracion
    params.N = N;
    params.beta = beta;
    params.gamma = gamma;
    [t_sim, Y_sim] = rk4_solver(@(t, y) sir_ode(t, y, params), [0, 14], [N-3; 3; 0], 0.05);

    [max_I, idx] = max(Y_sim(:, 2));
    conserv_err = max(abs(sum(Y_sim, 2) - N));
    fprintf('4. Simulacion RK4 (h=0.05): Pico I = %.1f en dia t = %.2f. Error conservacion = %.2e\n', ...
            max_I, t_sim(idx), conserv_err);
    fprintf('Pipeline CLI completado con exito.\n');
end

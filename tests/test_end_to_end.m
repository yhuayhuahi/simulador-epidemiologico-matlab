function pass = test_end_to_end()
% TEST_END_TO_END Valida el pipeline completo sobre el dataset clinico.
    fprintf('  [TEST] test_end_to_end...\n');
    pass = true;

    base_dir = fileparts(fileparts(mfilename('fullpath')));
    csv_file = fullfile(base_dir, 'data', 'influenza_campus_faltantes_20pct.csv');

    if ~exist(csv_file, 'file')
        error('test_end_to_end:FileNotFound', 'No se encontro el dataset clinico.');
    end

    data = readtable(csv_file);

    % Soporte para columnas en ingles o espanol
    if ismember('day', data.Properties.VariableNames)
        t_raw = data.day;
    else
        t_raw = data.dia;
    end

    if ismember('in_bed', data.Properties.VariableNames)
        I_raw = data.in_bed;
    elseif ismember('I_missing', data.Properties.VariableNames)
        I_raw = data.I_missing;
    else
        I_raw = data.infectados_activos;
    end

    if ismember('convalescent', data.Properties.VariableNames)
        R_raw = data.convalescent;
    elseif ismember('R_missing', data.Properties.VariableNames)
        R_raw = data.R_missing;
    elseif ismember('recuperados', data.Properties.VariableNames)
        R_raw = data.recuperados;
    else
        R_raw = zeros(size(I_raw));
    end

    N = 763;

    % 1. Reconstruccion de datos faltantes con Spline
    valid = ~isnan(I_raw);
    I_clean = cubic_spline_interp(t_raw(valid), I_raw(valid), t_raw);
    R_clean = cubic_spline_interp(t_raw(valid), R_raw(valid), t_raw);

    if any(isnan(I_clean)) || any(isnan(R_clean))
        fprintf('    FAIL: Quedaron valores NaN tras interpolacion.\n');
        pass = false;
    else
        fprintf('    PASS: 3 dias faltantes imputados con Splines (I(d3)=%.1f, I(d6)=%.1f, I(d10)=%.1f)\n', ...
                I_clean(4), I_clean(7), I_clean(11));
    end

    % 2. Calibracion de parametros
    [beta, gamma, R0, ~] = calibrate_sir_lsq(t_raw, I_clean, R_clean, N, 'gauss');
    fprintf('    Parametros calibrados: beta = %.4f, gamma = %.4f, R0 = %.2f\n', beta, gamma, R0);

    if beta < 1.0 || beta > 2.5 || gamma < 0.2 || gamma > 0.8 || R0 < 2.0 || R0 > 6.0
        fprintf('    FAIL: Parametros epidemiologicos fuera del rango clinico esperado.\n');
        pass = false;
    else
        fprintf('    PASS: Parametros epidemiologicos dentro de rango clinico esperado.\n');
    end

    % 3. Integracion RK4 y conservacion de poblacion
    params.N = N;
    params.beta = beta;
    params.gamma = gamma;
    [t_sim, Y_sim] = rk4_solver(@(t, y) sir_ode(t, y, params), [0, 14], [N-3; 3; 0], 0.05);

    pop_totals = sum(Y_sim, 2);
    conserv_err = max(abs(pop_totals - N));

    if conserv_err > 1e-10
        fprintf('    FAIL: Violacion de la ley de conservacion |S+I+R-N| = %e\n', conserv_err);
        pass = false;
    else
        fprintf('    PASS: Conservacion poblacional estricta verificada (|err| = %.2e)\n', conserv_err);
    end

    % 4. Deteccion de pico epidemico
    [max_I, idx_max] = max(Y_sim(:, 2));
    t_peak = t_sim(idx_max);
    fprintf('    Pico epidemico simulado: %d infectados en t = %.2f dias\n', round(max_I), t_peak);

    if max_I < 200 || max_I > 350 || t_peak < 4.0 || t_peak > 8.0
        fprintf('    FAIL: Pico epidemico fuera del intervalo del BMJ (1978).\n');
        pass = false;
    else
        fprintf('    PASS: Dinamica del pico coherente con el registro historico BMJ.\n');
    end
end

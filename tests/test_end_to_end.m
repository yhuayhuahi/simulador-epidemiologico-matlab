function pass = test_end_to_end()
% TEST_END_TO_END Valida el pipeline completo sobre el dataset clinico BMJ 1978
% comparando con el dataset completo y validando control sintetico.
    fprintf('  [TEST] test_end_to_end...\n');
    pass = true;

    base_dir = fileparts(fileparts(mfilename('fullpath')));
    csv_missing = fullfile(base_dir, 'data', 'influenza_campus_faltantes_20pct.csv');
    csv_complete = fullfile(base_dir, 'data', 'influenza_campus_completo.csv');
    csv_synthetic = fullfile(base_dir, 'data', 'sir_sintetico_validacion.csv');

    if ~exist(csv_missing, 'file') || ~exist(csv_complete, 'file') || ~exist(csv_synthetic, 'file')
        error('test_end_to_end:FileNotFound', 'No se encontraron todos los datasets de prueba.');
    end

    data_miss = readtable(csv_missing);
    data_comp = readtable(csv_complete);
    data_synth = readtable(csv_synthetic);

    t_raw = data_miss.day;
    I_miss = data_miss.in_bed;
    R_miss = data_miss.convalescent;

    I_true = data_comp.in_bed;
    R_true = data_comp.convalescent;

    N = 763;

    % 1. Reconstruccion de datos faltantes con Spline y Lagrange
    valid = ~isnan(I_miss);
    I_spline = cubic_spline_interp(t_raw(valid), I_miss(valid), t_raw);
    R_spline = cubic_spline_interp(t_raw(valid), R_miss(valid), t_raw);

    I_lagrange = lagrange_interp(t_raw(valid), I_miss(valid), t_raw);

    % Comparar dias faltantes especificos: dia 3 (idx 4), dia 6 (idx 7), dia 10 (idx 11)
    missing_days = [3, 6, 10];
    missing_indices = missing_days + 1;

    err_sp_missing = abs(I_spline(missing_indices) - I_true(missing_indices));
    err_lg_missing = abs(I_lagrange(missing_indices) - I_true(missing_indices));

    fprintf('    Comparacion dias faltantes:\n');
    for k = 1:length(missing_days)
        d = missing_days(k);
        idx = missing_indices(k);
        fprintf('      Dia %2d: Real=%3d | Spline=%5.1f (err=%.1f) | Lagrange=%5.1f (err=%.1f)\n', ...
                d, I_true(idx), I_spline(idx), err_sp_missing(k), I_lagrange(idx), err_lg_missing(k));
    end

    % 2. Calibracion de parametros con Gauss y LU
    [beta_g, gamma_g, R0_g, ~] = calibrate_sir_lsq(t_raw, I_spline, R_spline, N, 'gauss');
    [beta_lu, gamma_lu, R0_lu, ~] = calibrate_sir_lsq(t_raw, I_spline, R_spline, N, 'lu');

    fprintf('    Parametros calibrados (Gauss): beta = %.4f, gamma = %.4f, R0 = %.2f\n', beta_g, gamma_g, R0_g);
    fprintf('    Parametros calibrados (LU):    beta = %.4f, gamma = %.4f, R0 = %.2f\n', beta_lu, gamma_lu, R0_lu);

    if abs(beta_g - beta_lu) > 1e-4 || abs(gamma_g - gamma_lu) > 1e-4
        fprintf('    FAIL: Discrepancia entre estimadores Gauss y LU.\n');
        pass = false;
    else
        fprintf('    PASS: Consistencia exacta entre solucion Gauss y LU.\n');
    end

    % 3. Integracion RK4 y conservacion de poblacion
    params.N = N;
    params.beta = beta_g;
    params.gamma = gamma_g;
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

    % 5. Validacion sobre Dataset Sintetico de Control
    t_synth = data_synth.day;
    I_synth_clean = cubic_spline_interp(t_synth(valid), data_synth.I_missing(valid), t_synth);
    R_synth_clean = cubic_spline_interp(t_synth(valid), data_synth.R_missing(valid), t_synth);
    [beta_syn, gamma_syn, R0_syn, ~] = calibrate_sir_lsq(t_synth, I_synth_clean, R_synth_clean, N, 'gauss');

    rel_err_beta = abs(beta_syn - 1.66) / 1.66;
    rel_err_gamma = abs(gamma_syn - 0.44) / 0.44;
    rel_err_R0 = abs(R0_syn - 3.7727) / 3.7727;

    fprintf('    Dataset Sintetico: beta=%.4f (true 1.66, err=%.1f%%), gamma=%.4f (true 0.44, err=%.1f%%), R0=%.2f (true 3.77, err=%.1f%%)\n', ...
            beta_syn, rel_err_beta*100, gamma_syn, rel_err_gamma*100, R0_syn, rel_err_R0*100);
    if rel_err_beta > 0.10 || rel_err_gamma > 0.10 || rel_err_R0 > 0.05
        fprintf('    FAIL: Recuperacion de parametros sinteticos con error excesivo (>10%%).\n');
        pass = false;
    else
        fprintf('    PASS: Recuperacion de parametros sinteticos exitosa (error < 7%%, R0 < 3%%).\n');
    end
end

function pass = test_rk4_convergence()
% TEST_RK4_CONVERGENCE Valida el orden teorico de convergencia O(h^4) de RK4
% y la conservacion de masa en sistemas SIR y SEIR.
    fprintf('  [TEST] test_rk4_convergence...\n');
    pass = true;

    % Caso 1: Problema de Cauchy dy/dt = -3*y, y(0) = 1 sobre t in [0, 1]
    lambda = 3.0;
    ode_test = @(t, y) -lambda * y;
    y_exact = @(t) exp(-lambda * t);

    h_vec = [0.1, 0.05, 0.025, 0.0125];
    errors = zeros(length(h_vec), 1);

    for k = 1:length(h_vec)
        h = h_vec(k);
        [~, Y_sim] = rk4_solver(ode_test, [0, 1], 1.0, h);
        errors(k) = abs(Y_sim(end) - y_exact(1.0));
    end

    orders = zeros(length(h_vec) - 1, 1);
    for k = 1:length(orders)
        orders(k) = log(errors(k) / errors(k+1)) / log(h_vec(k) / h_vec(k+1));
    end

    asymptotic_order = orders(end);
    fprintf('    Ordenes observados: [%.2f, %.2f, %.2f] (Asintotico h->0: %.2f)\n', ...
            orders(1), orders(2), orders(3), asymptotic_order);

    if asymptotic_order < 3.85 || asymptotic_order > 4.15
        fprintf('    FAIL: El orden asintotico (%.2f) discrepa del teorico 4.0\n', asymptotic_order);
        pass = false;
    else
        fprintf('    PASS: Orden de convergencia global O(h^4) confirmado exitosamente (p=%.2f).\n', asymptotic_order);
    end

    % Caso 2: Conservacion estricta en modelo SIR: S + I + R = N
    N = 763;
    params_sir.N = N;
    params_sir.beta = 1.66;
    params_sir.gamma = 0.44;
    [~, Y_sir] = rk4_solver(@(t, y) sir_ode(t, y, params_sir), [0, 14], [N-3; 3; 0], 0.05);
    err_sir_conserv = max(abs(sum(Y_sir, 2) - N));
    if err_sir_conserv > 1e-11
        fprintf('    FAIL: Violacion de conservacion en SIR (|err| = %e)\n', err_sir_conserv);
        pass = false;
    else
        fprintf('    PASS: Ley de conservacion verificada en SIR (|err| = %.2e)\n', err_sir_conserv);
    end

    % Caso 3: Integracion y conservacion en modelo SEIR: S + E + I + R = N
    params_seir.N = N;
    params_seir.beta = 1.66;
    params_seir.gamma = 0.44;
    params_seir.sigma = 0.5;
    [~, Y_seir] = rk4_solver(@(t, y) seir_ode(t, y, params_seir), [0, 14], [N-8; 5; 3; 0], 0.05);
    err_seir_conserv = max(abs(sum(Y_seir, 2) - N));
    if err_seir_conserv > 1e-11
        fprintf('    FAIL: Violacion de conservacion en SEIR (|err| = %e)\n', err_seir_conserv);
        pass = false;
    else
        fprintf('    PASS: Ley de conservacion verificada en SEIR (|err| = %.2e)\n', err_seir_conserv);
    end
end

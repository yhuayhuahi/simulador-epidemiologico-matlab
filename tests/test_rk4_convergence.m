function pass = test_rk4_convergence()
% TEST_RK4_CONVERGENCE Valida el orden teorico de convergencia O(h^4) de RK4.
    fprintf('  [TEST] test_rk4_convergence...\n');
    pass = true;

    % Problema de Cauchy: dy/dt = -3*y, y(0) = 1 sobre t in [0, 1]
    % Solucion exacta: y(t) = exp(-3*t)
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

    % Calculo del orden aparente: p = log(E_k / E_{k+1}) / log(h_k / h_{k+1})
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
end

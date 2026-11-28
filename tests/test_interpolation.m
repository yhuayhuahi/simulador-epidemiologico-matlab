function pass = test_interpolation()
% TEST_INTERPOLATION Pruebas unitarias de Splines Cubicos y Lagrange.
    fprintf('  [TEST] test_interpolation...\n');
    pass = true;

    % Caso 1: Reconstruccion exacta en nodos conocidos
    x_nodes = [0; 1; 2; 4; 5];
    y_nodes = [2; 5; 3; 8; 1];

    [y_sp_nodes, coeffs] = cubic_spline_interp(x_nodes, y_nodes, x_nodes);
    y_lg_nodes = lagrange_interp(x_nodes, y_nodes, x_nodes);

    err_sp = max(abs(y_sp_nodes - y_nodes));
    err_lg = max(abs(y_lg_nodes - y_nodes));

    if err_sp > 1e-12 || err_lg > 1e-12
        fprintf('    FAIL: Error en interpolacion exacta de nodos (Spline: %e, Lagrange: %e)\n', err_sp, err_lg);
        pass = false;
    else
        fprintf('    PASS: Interpolacion exacta en nodos (Spline=%.2e, Lagrange=%.2e)\n', err_sp, err_lg);
    end

    % Caso 2: Verificacion de frontera natural en Splines: c_1 = 0 y c_n = 0
    if abs(coeffs.c_all(1)) > 1e-12 || abs(coeffs.c_all(end)) > 1e-12
        fprintf('    FAIL: Fronteras naturales S''''(x0) ~= 0 o S''''(xn) ~= 0\n');
        pass = false;
    else
        fprintf('    PASS: Frontera natural de Splines verificada (c1=0, cn=0)\n');
    end

    % Caso 3: Fenomeno de Runge en f(x) = 1/(1+25*x^2) en [-1, 1]
    f_runge = @(x) 1.0 ./ (1.0 + 25.0 * x.^2);
    x_r_nodes = linspace(-1, 1, 9)';
    y_r_nodes = f_runge(x_r_nodes);
    x_dense = linspace(-0.95, 0.95, 50)';
    y_exact = f_runge(x_dense);

    y_sp_eval = cubic_spline_interp(x_r_nodes, y_r_nodes, x_dense);
    y_lg_eval = lagrange_interp(x_r_nodes, y_r_nodes, x_dense);

    err_sp_runge = max(abs(y_sp_eval - y_exact));
    err_lg_runge = max(abs(y_lg_eval - y_exact));
    rmse_sp = sqrt(mean((y_sp_eval - y_exact).^2));
    rmse_lg = sqrt(mean((y_lg_eval - y_exact).^2));

    fprintf('    Metricas Runge: Spline max=%.4f (RMSE=%.4f) vs Lagrange max=%.4f (RMSE=%.4f)\n', ...
            err_sp_runge, rmse_sp, err_lg_runge, rmse_lg);

    if err_sp_runge >= err_lg_runge || rmse_sp >= rmse_lg
        fprintf('    FAIL: Spline no supero a Lagrange frente al fenomeno de Runge.\n');
        pass = false;
    else
        fprintf('    PASS: Spline mitiga fuertemente el fenomeno de Runge.\n');
    end
end

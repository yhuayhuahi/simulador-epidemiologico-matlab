function pass = test_linear_systems()
% TEST_LINEAR_SYSTEMS Pruebas unitarias para eliminacion gaussiana y LU.
    fprintf('  [TEST] test_linear_systems...\n');
    pass = true;

    % Caso 1: Matriz de Hilbert 4x4 (mal condicionada)
    H = zeros(4, 4);
    for i = 1:4
        for j = 1:4
            H(i, j) = 1.0 / (i + j - 1);
        end
    end
    x_exact = [1; 1; 1; 1];
    b = H * x_exact;

    [x_gauss, det_gauss, sing_g] = gauss_elim_pivot(H, b);
    [x_lu, L, U, P] = lu_factorization(H, b);

    err_g = max(abs(x_gauss - x_exact));
    err_lu = max(abs(x_lu - x_exact));

    if sing_g || err_g > 1e-8 || err_lu > 1e-8
        fprintf('    FAIL: Error en Hilbert 4x4 (Gauss: %e, LU: %e)\n', err_g, err_lu);
        pass = false;
    else
        fprintf('    PASS: Hilbert 4x4 resuelto correctamente (err Gauss=%.2e, err LU=%.2e)\n', err_g, err_lu);
    end

    % Caso 2: Matriz singular (filas linealmente dependientes)
    A_sing = [1 2 3; 4 5 6; 2 4 6];
    b_sing = [1; 2; 3];
    [~, ~, is_sing] = gauss_elim_pivot(A_sing, b_sing);
    if ~is_sing
        fprintf('    FAIL: No se detecto matriz singular en Gauss.\n');
        pass = false;
    else
        fprintf('    PASS: Deteccion de singularidad exitosa en Gauss.\n');
    end

    % Caso 3: Verificacion PA = LU
    A_rand = [4 1 -1; 2 5 2; 1 2 4];
    [~, L3, U3, P3] = lu_factorization(A_rand, [1; 2; 3]);
    diff_lu = norm(P3 * A_rand - L3 * U3, 'fro');
    if diff_lu > 1e-12
        fprintf('    FAIL: Descomposicion P*A ~= L*U (diff = %e)\n', diff_lu);
        pass = false;
    else
        fprintf('    PASS: Reconstruccion P*A = L*U exacta (diff=%.2e)\n', diff_lu);
    end
end

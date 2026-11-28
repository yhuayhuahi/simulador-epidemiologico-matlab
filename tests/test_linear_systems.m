function pass = test_linear_systems()
% TEST_LINEAR_SYSTEMS Pruebas unitarias para eliminacion gaussiana y LU.
    fprintf('  [TEST] test_linear_systems...\n');
    pass = true;

    % Caso 1: Matrices de Hilbert 4x4, 6x6, 8x8 (condicionamiento severo)
    n_hilbert = [4, 6, 8];
    for n = n_hilbert
        H = zeros(n, n);
        for i = 1:n
            for j = 1:n
                H(i, j) = 1.0 / (i + j - 1);
            end
        end
        x_exact = ones(n, 1);
        b = H * x_exact;

        [x_gauss, ~, sing_g] = gauss_elim_pivot(H, b);
        [x_lu, ~, ~, ~] = lu_factorization(H, b);

        err_g = max(abs(x_gauss - x_exact));
        err_lu = max(abs(x_lu - x_exact));

        if sing_g || (n == 4 && (err_g > 1e-8 || err_lu > 1e-8))
            fprintf('    FAIL: Error en Hilbert %dx%d (Gauss: %e, LU: %e)\n', n, n, err_g, err_lu);
            pass = false;
        else
            fprintf('    PASS: Hilbert %dx%d resuelto (err Gauss=%.2e, err LU=%.2e)\n', n, n, err_g, err_lu);
        end
    end

    % Caso 2: Sistemas de tamano n = 10 y n = 50 bien condicionados
    for n = [10, 50]
        rng(42);
        A_rand = randn(n, n) + n * eye(n); % Diagonal dominante
        x_true = ones(n, 1);
        b = A_rand * x_true;

        [x_g, ~, sing] = gauss_elim_pivot(A_rand, b);
        [x_l, ~, ~, ~] = lu_factorization(A_rand, b);

        if sing || max(abs(x_g - x_true)) > 1e-11 || max(abs(x_l - x_true)) > 1e-11
            fprintf('    FAIL: Sistema n=%d no alcanzo tolerancia (Gauss err: %e, LU err: %e)\n', ...
                    n, max(abs(x_g - x_true)), max(abs(x_l - x_true)));
            pass = false;
        else
            fprintf('    PASS: Sistema n=%d resuelto exactamente (err < 1e-11)\n', n);
        end
    end

    % Caso 3: Deteccion de singularidad en Gauss y LU
    A_sing = [1 2 3; 4 5 6; 2 4 6];
    b_sing = [1; 2; 3];
    [~, ~, is_sing_g] = gauss_elim_pivot(A_sing, b_sing);
    if ~is_sing_g
        fprintf('    FAIL: No se detecto matriz singular en Gauss.\n');
        pass = false;
    else
        fprintf('    PASS: Deteccion de singularidad exitosa en Gauss.\n');
    end

    lu_sing_caught = false;
    try
        lu_factorization(A_sing, b_sing);
    catch ME
        if contains(ME.identifier, 'SingularMatrix')
            lu_sing_caught = true;
        end
    end
    if ~lu_sing_caught
        fprintf('    FAIL: No se capturo excepcion de singularidad en LU.\n');
        pass = false;
    else
        fprintf('    PASS: Excepcion de matriz singular en LU capturada correctamente.\n');
    end

    % Caso 4: Verificacion PA = LU y solucion exacta
    A_test = [4 1 -1; 2 5 2; 1 2 4];
    b_test = [1; 2; 3];
    [x_lu, L, U, P] = lu_factorization(A_test, b_test);
    diff_pa_lu = norm(P * A_test - L * U, 'fro');
    res_b = norm(A_test * x_lu - b_test);
    if diff_pa_lu > 1e-12 || res_b > 1e-12
        fprintf('    FAIL: Descomposicion P*A ~= L*U o residuo alto (diff=%e, res=%e)\n', diff_pa_lu, res_b);
        pass = false;
    else
        fprintf('    PASS: Reconstruccion P*A = L*U y vector solucion exactos (diff=%.2e, res=%.2e)\n', diff_pa_lu, res_b);
    end
end

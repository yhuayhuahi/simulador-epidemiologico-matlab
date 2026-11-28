function pass = test_edge_cases()
% TEST_EDGE_CASES Valida manejo de errores y casos limites.
    fprintf('  [TEST] test_edge_cases...\n');
    pass = true;

    % Caso 1: h <= 0 en RK4 debe lanzar error controlado
    h_error_caught = false;
    try
        rk4_solver(@(t, y) -y, [0, 1], 1.0, -0.1);
    catch ME
        if strcmp(ME.identifier, 'rk4_solver:InvalidStepSize')
            h_error_caught = true;
        end
    end
    if ~h_error_caught
        fprintf('    FAIL: No se capturo excepcion ante h <= 0.\n');
        pass = false;
    else
        fprintf('    PASS: Validacion de paso h <= 0 correcta.\n');
    end

    % Caso 2: t_span invalido (tf <= t0)
    tspan_error_caught = false;
    try
        rk4_solver(@(t, y) -y, [2, 1], 1.0, 0.1);
    catch ME
        if strcmp(ME.identifier, 'rk4_solver:InvalidTimeSpan')
            tspan_error_caught = true;
        end
    end
    if ~tspan_error_caught
        fprintf('    FAIL: No se capturo excepcion ante tf <= t0.\n');
        pass = false;
    else
        fprintf('    PASS: Validacion de t_span invalido correcta.\n');
    end

    % Caso 3: Spline con menos de 2 nodos
    spline_nodes_caught = false;
    try
        cubic_spline_interp([1], [2], [1]);
    catch ME
        if strcmp(ME.identifier, 'cubic_spline_interp:InsufficientNodes')
            spline_nodes_caught = true;
        end
    end
    if ~spline_nodes_caught
        fprintf('    FAIL: No se capturo excepcion con nodos insuficientes en Splines.\n');
        pass = false;
    else
        fprintf('    PASS: Validacion de nodos minimos en Splines correcta.\n');
    end
end

function all_passed = run_all_tests()
% RUN_ALL_TESTS Ejecutor maestro de la bateria de pruebas QA.
% Retorna true si todas las pruebas pasan exitosamente y exporta
% qa_summary.txt y qa_results.mat en la carpeta tests/.

    root_dir = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root_dir, 'src', 'numerics'));
    addpath(fullfile(root_dir, 'src', 'models'));
    addpath(fullfile(root_dir, 'tests'));

    test_list = {
        @test_linear_systems, 'Sistemas Lineales (Gauss / LU / Hilbert)'; ...
        @test_interpolation,  'Interpolacion (Splines / Lagrange / Runge)'; ...
        @test_rk4_convergence,'Convergencia RK4 O(h^4) / Cauchy / SEIR'; ...
        @test_edge_cases,     'Casos Limite y Validaciones de Entrada'; ...
        @test_end_to_end,     'Pipeline End-to-End Dataset Clinico BMJ'
    };

    num_tests = size(test_list, 1);
    results = cell(num_tests, 3);
    all_passed = true;

    fprintf('\n=================================================================\n');
    fprintf('  INICIANDO BATERIA DE PRUEBAS DE CALIDAD (QA TEST SUITE)\n');
    fprintf('  Simulador Epidemiologico — Version v0.9-beta\n');
    fprintf('=================================================================\n\n');

    total_timer = tic;

    for i = 1:num_tests
        test_fn = test_list{i, 1};
        test_desc = test_list{i, 2};

        t_start = tic;
        try
            passed = test_fn();
        catch ME
            fprintf('    ERROR EXCEPCION: %s\n', ME.message);
            passed = false;
        end
        elapsed = toc(t_start);

        results{i, 1} = test_desc;
        results{i, 2} = passed;
        results{i, 3} = elapsed;

        if ~passed
            all_passed = false;
        end
        fprintf('\n');
    end

    total_elapsed = toc(total_timer);

    % Reporte por consola
    fprintf('=================================================================\n');
    fprintf('  RESUMEN DE RESULTADOS DE ASEGURAMIENTO DE CALIDAD (QA)\n');
    fprintf('=================================================================\n');
    fprintf('  %-40s | %-8s | %-8s\n', 'Suite de Pruebas', 'Estado', 'Tiempo');
    fprintf('  %s\n', repmat('-', 1, 62));

    for i = 1:num_tests
        if results{i, 2}
            status_str = 'PASSED';
        else
            status_str = 'FAILED';
        end
        fprintf('  %-40s | %-8s | %6.3f s\n', results{i, 1}, status_str, results{i, 3});
    end

    fprintf('  %s\n', repmat('-', 1, 62));
    fprintf('  Tiempo total de ejecucion: %.3f s\n', total_elapsed);
    if all_passed
        fprintf('  ESTADO FINAL: TODAS LAS PRUEBAS PASARON EXITOSAMENTE (100%%)\n');
    else
        fprintf('  ESTADO FINAL: HUBO FALLOS EN LA SUITE DE PRUEBAS\n');
    end
    fprintf('=================================================================\n\n');

    % Guardar resumen en archivo de texto tests/qa_summary.txt
    summary_file = fullfile(root_dir, 'tests', 'qa_summary.txt');
    fid = fopen(summary_file, 'w');
    if fid ~= -1
        fprintf(fid, "REPORTE DE ASEGURAMIENTO DE LA CALIDAD (QA)\n");
        fprintf(fid, "Fecha: %s\n", datestr(now));
        fprintf(fid, "Version: v0.9-beta\n\n");
        for i = 1:num_tests
            st = 'FAILED';
            if results{i, 2}, st = 'PASSED'; end
            fprintf(fid, "%-40s | %-8s | %6.3f s\n", results{i, 1}, st, results{i, 3});
        end
        fprintf(fid, "\nTiempo total: %.3f s\n", total_elapsed);
        if all_passed
            fprintf(fid, "Estado final: 100%% PASSED\n");
        else
            fprintf(fid, "Estado final: FAILED\n");
        end
        fclose(fid);
    end

    % Guardar variables en tests/qa_results.mat
    mat_file = fullfile(root_dir, 'tests', 'qa_results.mat');
    save(mat_file, 'results', 'total_elapsed', 'all_passed');
end

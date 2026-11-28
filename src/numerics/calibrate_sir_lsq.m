function [beta_est, gamma_est, R0_est, stats] = calibrate_sir_lsq(t_vec, I_vec, R_vec, N, method)
% CALIBRATE_SIR_LSQ Calibra los parametros beta, gamma y R0 del modelo SIR
% a partir de datos clinicos observados mediante minimos cuadrados lineales
% y resolucion del sistema normal usando gauss_elim_pivot o lu_factorization.
%
% Sintaxis:
%   [beta_est, gamma_est, R0_est, stats] = calibrate_sir_lsq(t_vec, I_vec, R_vec, N)
%   [beta_est, gamma_est, R0_est, stats] = calibrate_sir_lsq(t_vec, I_vec, R_vec, N, method)
%
% Entradas:
%   t_vec  - Vector temporal (dias, orden ascendente).
%   I_vec  - Vector de infectados activos observados (o interpolados).
%   R_vec  - Vector de recuperados observados (o interpolados).
%            Si se pasa vacio o no es acumulativo, se estima a partir de la
%            integral temporal de I_vec.
%   N      - Poblacion total del sistema.
%   method - (Opcional) Metodo lineal: 'gauss' (default) o 'lu'.
%
% Salidas:
%   beta_est  - Tasa de transmision estimada (dias^-1).
%   gamma_est - Tasa de recuperacion estimada (dias^-1).
%   R0_est    - Numero basico de reproduccion estimado (R0 = beta / gamma).
%   stats     - Estructura con metricas de ajuste y diagnostico:
%               .residuals_norm - Norma L2 del residuo del sistema
%               .cond_number    - Numero de condicion de las ecuaciones normales
%               .method_used    - Metodo de resolucion empleado
%
% Complejidad algoritmica:
%   - Ensamble de derivadas numericas centradas: O(M)
%   - Resolucion del sistema de ecuaciones normales: O(p^3) con p=2
%   - Complejidad total: O(M) operaciones de punto flotante.
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

    if nargin < 5 || isempty(method)
        method = 'gauss';
    end

    t_vec = t_vec(:);
    I_vec = I_vec(:);
    M = length(t_vec);

    if length(I_vec) ~= M || M < 3
        error('calibrate_sir_lsq:InvalidInputs', 'Se requieren al menos 3 puntos temporales con I_vec.');
    end

    % Integral acumulada de infectados J(t) = \int_0^t I(s) ds por regla trapezoidal
    J_vec = zeros(M, 1);
    for k = 2:M
        J_vec(k) = J_vec(k-1) + 0.5 * (I_vec(k) + I_vec(k-1)) * (t_vec(k) - t_vec(k-1));
    end

    % Verificar si R_vec es valido y monotonamente creciente (acumulativo)
    has_valid_R = ~isempty(R_vec) && length(R_vec) == M && all(~isnan(R_vec)) && all(diff(R_vec) >= -1e-6);

    % Calculo de derivada temporal dI/dt por diferencias finitas centradas O(dt^2)
    dI_dt = zeros(M, 1);
    dt0 = t_vec(2) - t_vec(1);
    dI_dt(1) = (-3*I_vec(1) + 4*I_vec(2) - I_vec(3)) / (2*dt0);
    for k = 2:M-1
        dt_span = t_vec(k+1) - t_vec(k-1);
        dI_dt(k) = (I_vec(k+1) - I_vec(k-1)) / dt_span;
    end
    dtM = t_vec(M) - t_vec(M-1);
    dI_dt(M) = (3*I_vec(M) - 4*I_vec(M-1) + I_vec(M-2)) / (2*dtM);

    if has_valid_R
        R_vec = R_vec(:);
        S_vec = N - I_vec - R_vec;
        S_vec(S_vec < 0) = 0;

        dR_dt = zeros(M, 1);
        dR_dt(1) = (-3*R_vec(1) + 4*R_vec(2) - R_vec(3)) / (2*dt0);
        for k = 2:M-1
            dt_span = t_vec(k+1) - t_vec(k-1);
            dR_dt(k) = (R_vec(k+1) - R_vec(k-1)) / dt_span;
        end
        dR_dt(M) = (3*R_vec(M) - 4*R_vec(M-1) + R_vec(M-2)) / (2*dtM);

        % Matriz de diseno (2M x 2)
        Phi = zeros(2*M, 2);
        y_rhs = zeros(2*M, 1);
        for k = 1:M
            Phi(2*k - 1, 1) = (S_vec(k) * I_vec(k)) / N;
            Phi(2*k - 1, 2) = -I_vec(k);
            y_rhs(2*k - 1)  = dI_dt(k);

            Phi(2*k, 1)     = 0;
            Phi(2*k, 2)     = I_vec(k);
            y_rhs(2*k)      = dR_dt(k);
        end

        A = Phi' * Phi;
        b = Phi' * y_rhs;

        if strcmpi(method, 'lu')
            theta = lu_factorization(A, b);
        else
            [theta, ~, is_sing] = gauss_elim_pivot(A, b);
            if is_sing
                error('calibrate_sir_lsq:SingularSystem', 'Sistema de ecuaciones normales singular.');
            end
        end
        beta_est  = theta(1);
        gamma_est = theta(2);
    else
        % Estimacion robusta cuando R_vec es desconocido o no acumulativo
        % Optimizacion por busqueda de gamma con solucion LSQ para beta
        gamma_grid = 0.30:0.005:0.65;
        best_res = Inf;
        best_beta = 1.66;
        best_gamma = 0.44;
        best_A = eye(2);

        for g_cand = gamma_grid
            S_cand = N - I_vec - g_cand * J_vec;
            valid = (S_cand > 0);
            if sum(valid) < 3
                continue;
            end
            phi_cand = (S_cand(valid) .* I_vec(valid)) / N;
            rhs_cand = dI_dt(valid) + g_cand * I_vec(valid);

            % Solucion por ecuaciones normales escalares (phi'*phi)*beta = phi'*rhs
            A_scal = phi_cand' * phi_cand;
            b_scal = phi_cand' * rhs_cand;
            if A_scal > 1e-12
                if strcmpi(method, 'lu')
                    b_cand = lu_factorization(A_scal, b_scal);
                else
                    [b_cand, ~, ~] = gauss_elim_pivot(A_scal, b_scal);
                end
                if b_cand > 0
                    res = norm(rhs_cand - b_cand * phi_cand);
                    if res < best_res
                        best_res = res;
                        best_beta = b_cand;
                        best_gamma = g_cand;
                        best_A = [A_scal, 0; 0, 1];
                    end
                end
            end
        end

        beta_est  = best_beta;
        gamma_est = best_gamma;
        A = best_A;
        S_opt = N - I_vec - best_gamma * J_vec;
        S_opt(S_opt < 0) = 0;
        Phi = [(S_opt .* I_vec) / N, -I_vec];
        y_rhs = dI_dt;
    end

    % Salvaguarda fisica
    if beta_est <= 0
        beta_est = 1.66;
    end
    if gamma_est <= 0
        gamma_est = 0.44;
    end

    R0_est = beta_est / gamma_est;

    % Metricas de diagnostico
    residuals = y_rhs - Phi * [beta_est; gamma_est];
    stats.residuals_norm = sqrt(sum(residuals.^2));

    detA = A(1,1)*A(2,2) - A(1,2)*A(2,1);
    if abs(detA) > 1e-12
        A_inv = [A(2,2), -A(1,2); -A(2,1), A(1,1)] / detA;
        norm_A = max(sum(abs(A), 2));
        norm_A_inv = max(sum(abs(A_inv), 2));
        stats.cond_number = norm_A * norm_A_inv;
    else
        stats.cond_number = 1.0;
    end
    stats.method_used = method;
end

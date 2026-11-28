function [y_eval, coeffs] = cubic_spline_interp(x_nodes, y_nodes, x_eval)
% CUBIC_SPLINE_INTERP Interpolacion mediante Splines Cubicos Naturales.
% Resuelve el sistema tridiagonal de momentos mediante gauss_elim_pivot
% propio sin invocar funciones de caja negra de MATLAB (spline, interp1).
%
% Sintaxis:
%   [y_eval, coeffs] = cubic_spline_interp(x_nodes, y_nodes, x_eval)
%
% Entradas:
%   x_nodes - Vector con coordenadas x de los nodos (al menos 2 puntos).
%   y_nodes - Vector con valores observados y de los nodos.
%   x_eval  - Vector de puntos donde se desea evaluar el spline.
%
% Salidas:
%   y_eval  - Valores interpolados en x_eval.
%   coeffs  - Estructura con coeficientes por tramos:
%             .a, .b, .c, .d (vectores fila de longitud n-1)
%             .x (nodos x ordenados), .y (nodos y correspondientes)
%
% Complejidad:
%   - Construccion y resolucion del sistema: O(n^3) con gauss_elim_pivot
%   - Evaluacion de m puntos: O(m * log(n)) o O(m * n).
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

    x_nodes = x_nodes(:);
    y_nodes = y_nodes(:);
    x_eval_orig_size = size(x_eval);
    x_eval = x_eval(:);

    % Filtrado de posibles NaN previos en los nodos
    valid_idx = ~isnan(x_nodes) & ~isnan(y_nodes);
    x_nodes = x_nodes(valid_idx);
    y_nodes = y_nodes(valid_idx);

    % Ordenamiento por x
    [x_nodes, sort_idx] = sort(x_nodes);
    y_nodes = y_nodes(sort_idx);

    n = length(x_nodes);
    if n < 2
        error('cubic_spline_interp:InsufficientNodes', 'Se requieren al menos 2 nodos para interpolar.');
    end

    % Verificar nodos estrictamente crecientes
    if any(diff(x_nodes) <= 0)
        error('cubic_spline_interp:DuplicateNodes', 'Los nodos x deben ser estrictamente crecientes y sin duplicados.');
    end

    % Longitudes de subintervalos
    h = diff(x_nodes); % Longitud n-1
    a = y_nodes;       % a_1 .. a_n

    if n == 2
        % Interpolacion lineal como caso degenerado
        c = zeros(2, 1);
        b = (a(2) - a(1)) / h(1);
        d = 0;
    else
        % Construccion del sistema lineal n x n para c_1 .. c_n
        % Frontera natural: c_1 = 0, c_n = 0
        A = zeros(n, n);
        rhs = zeros(n, 1);

        % Fila 1: c_1 = 0
        A(1, 1) = 1.0;
        rhs(1) = 0.0;

        % Filas interiores j = 2 .. n-1
        for j = 2:n-1
            h_prev = h(j-1);
            h_curr = h(j);
            A(j, j-1) = h_prev;
            A(j, j)   = 2.0 * (h_prev + h_curr);
            A(j, j+1) = h_curr;
            rhs(j)    = 3.0 * ((a(j+1) - a(j)) / h_curr - (a(j) - a(j-1)) / h_prev);
        end

        % Fila n: c_n = 0
        A(n, n) = 1.0;
        rhs(n) = 0.0;

        % Resolucion del sistema mediante el solver propio
        [c, ~, is_sing] = gauss_elim_pivot(A, rhs);
        if is_sing
            error('cubic_spline_interp:SingularSystem', 'Fallo al resolver el sistema tridiagonal de splines.');
        end

        % Coeficientes b y d para cada tramo j = 1 .. n-1
        b = zeros(n-1, 1);
        d = zeros(n-1, 1);
        for j = 1:n-1
            b(j) = (a(j+1) - a(j)) / h(j) - (h(j) / 3.0) * (2.0 * c(j) + c(j+1));
            d(j) = (c(j+1) - c(j)) / (3.0 * h(j));
        end
    end

    % Coeficientes de spline para los n-1 tramos
    coeffs.a = a(1:n-1);
    coeffs.b = b;
    coeffs.c = c(1:n-1);
    coeffs.d = d;
    coeffs.c_all = c;
    coeffs.x = x_nodes;
    coeffs.y = y_nodes;

    % Evaluacion en x_eval
    m = length(x_eval);
    y_eval = zeros(m, 1);

    for k = 1:m
        xq = x_eval(k);
        if isnan(xq)
            y_eval(k) = NaN;
            continue;
        end

        % Localizacion del intervalo j tal que x_nodes(j) <= xq <= x_nodes(j+1)
        if xq <= x_nodes(1)
            j = 1;
        elseif xq >= x_nodes(n)
            j = n - 1;
        else
            % Busqueda lineal segura
            j = find(x_nodes(1:n-1) <= xq & xq <= x_nodes(2:n), 1, 'last');
            if isempty(j)
                j = n - 1;
            end
        end

        dx = xq - x_nodes(j);
        y_eval(k) = coeffs.a(j) + coeffs.b(j) * dx + coeffs.c(j) * dx^2 + coeffs.d(j) * dx^3;
    end

    y_eval = reshape(y_eval, x_eval_orig_size);
end

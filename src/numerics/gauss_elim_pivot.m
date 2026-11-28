function [x, det_A, is_singular] = gauss_elim_pivot(A, b, tol)
% GAUSS_ELIM_PIVOT Resuelve el sistema lineal A*x = b mediante eliminacion
% gaussiana con pivoteo parcial por filas.
%
% Sintaxis:
%   [x, det_A, is_singular] = gauss_elim_pivot(A, b)
%   [x, det_A, is_singular] = gauss_elim_pivot(A, b, tol)
%
% Entradas:
%   A   - Matriz de coeficientes de tamano (n x n).
%   b   - Vector columna de terminos independientes de tamano (n x 1).
%   tol - (Opcional) Tolerancia absoluta para deteccion de singularidad.
%         Por defecto: 1e-12.
%
% Salidas:
%   x           - Vector solucion de tamano (n x 1).
%   det_A       - Determinante de la matriz A calculado como el producto
%                 de los pivotes considerando los intercambios de fila.
%   is_singular - Booleano logico (true si |pivote| < tol).
%
% Complejidad algoritmica:
%   - Tiempo: O(n^3) en la etapa de eliminacion hacia adelante,
%             O(n^2) en la sustitucion regresiva.
%   - Espacio: O(n^2) en memoria auxiliar para la matriz aumentada.
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

    if nargin < 3 || isempty(tol)
        tol = 1e-12;
    end

    [m, n] = size(A);
    if m ~= n
        error('gauss_elim_pivot:DimensionMismatch', 'La matriz A debe ser cuadrada (n x n).');
    end
    if length(b) ~= n || size(b, 2) ~= 1
        b = b(:); % Asegurar vector columna
        if length(b) ~= n
            error('gauss_elim_pivot:DimensionMismatch', 'El vector b debe tener dimension compatible con A.');
        end
    end

    % Construccion de la matriz aumentada [A | b]
    Aug = [double(A), double(b)];
    num_swaps = 0;
    is_singular = false;

    % Etapa 1: Eliminacion hacia adelante con pivoteo parcial
    for k = 1:n-1
        % Busqueda del pivote maximo en la columna k (desde la fila k hasta n)
        [max_val, rel_idx] = max(abs(Aug(k:n, k)));
        p = k + rel_idx - 1;

        if max_val < tol
            is_singular = true;
            x = NaN(n, 1);
            det_A = 0;
            return;
        end

        % Intercambio de filas si el pivote maximo no esta en la diagonal actual
        if p ~= k
            Aug([k, p], :) = Aug([p, k], :);
            num_swaps = num_swaps + 1;
        end

        % Eliminacion por debajo del pivote
        for i = k+1:n
            factor = Aug(i, k) / Aug(k, k);
            Aug(i, k:n+1) = Aug(i, k:n+1) - factor * Aug(k, k:n+1);
        end
    end

    % Verificacion del ultimo pivote en la diagonal
    if abs(Aug(n, n)) < tol
        is_singular = true;
        x = NaN(n, 1);
        det_A = 0;
        return;
    end

    % Calculo exacto del determinante
    det_A = prod(diag(Aug(1:n, 1:n))) * (-1)^num_swaps;

    % Etapa 2: Sustitucion regresiva
    x = zeros(n, 1);
    x(n) = Aug(n, n+1) / Aug(n, n);
    for i = n-1:-1:1
        x(i) = (Aug(i, n+1) - Aug(i, i+1:n) * x(i+1:n)) / Aug(i, i);
    end
end

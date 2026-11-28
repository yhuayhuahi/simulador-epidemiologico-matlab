function [x, L, U, P] = lu_factorization(A, b, tol)
% LU_FACTORIZATION Resuelve el sistema A*x = b mediante factorizacion
% PA = LU con pivoteo parcial por filas.
%
% Sintaxis:
%   [x, L, U, P] = lu_factorization(A, b)
%   [x, L, U, P] = lu_factorization(A, b, tol)
%
% Entradas:
%   A   - Matriz cuadrada de coeficientes (n x n).
%   b   - Vector columna de terminos independientes (n x 1).
%   tol - (Opcional) Tolerancia absoluta para pivote nulo. Por defecto 1e-12.
%
% Salidas:
%   x   - Vector solucion del sistema A*x = b.
%   L   - Matriz triangular inferior con unos en la diagonal principal.
%   U   - Matriz triangular superior con los pivotes en la diagonal.
%   P   - Matriz de permutacion tal que P*A = L*U.
%
% Complejidad algoritmica:
%   - Factorizacion LU: O(2/3 * n^3) operaciones de punto flotante.
%   - Sustitucion progresiva (L*y = P*b): O(n^2).
%   - Sustitucion regresiva (U*x = y): O(n^2).
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

    if nargin < 3 || isempty(tol)
        tol = 1e-12;
    end

    [m, n] = size(A);
    if m ~= n
        error('lu_factorization:DimensionMismatch', 'La matriz A debe ser cuadrada.');
    end
    b = b(:);
    if length(b) ~= n
        error('lu_factorization:DimensionMismatch', 'Dimension incompatible entre A y b.');
    end

    U = double(A);
    L = eye(n);
    P = eye(n);

    % Factorizacion PA = LU con pivoteo parcial
    for k = 1:n-1
        [max_val, rel_p] = max(abs(U(k:n, k)));
        p = k + rel_p - 1;

        if max_val < tol
            error('lu_factorization:SingularMatrix', 'La matriz es singular o casi singular (|pivote| < tol).');
        end

        % Intercambio de filas en U, P y subdiagonal de L
        if p ~= k
            U([k, p], k:n) = U([p, k], k:n);
            P([k, p], :)   = P([p, k], :);
            if k > 1
                L([k, p], 1:k-1) = L([p, k], 1:k-1);
            end
        end

        % Eliminacion y almacenamiento de multiplicadores en L
        for i = k+1:n
            factor = U(i, k) / U(k, k);
            L(i, k) = factor;
            U(i, k:n) = U(i, k:n) - factor * U(k, k:n);
        end
    end

    if abs(U(n, n)) < tol
        error('lu_factorization:SingularMatrix', 'Elemento U(n,n) singular (|pivote| < tol).');
    end

    % Paso 1: Aplicar permutacion a b: b_perm = P * b
    b_perm = P * b;

    % Paso 2: Sustitucion progresiva L * y = b_perm
    y = zeros(n, 1);
    for i = 1:n
        if i == 1
            y(i) = b_perm(i);
        else
            y(i) = b_perm(i) - L(i, 1:i-1) * y(1:i-1);
        end
    end

    % Paso 3: Sustitucion regresiva U * x = y
    x = zeros(n, 1);
    for i = n:-1:1
        if i == n
            x(i) = y(i) / U(i, i);
        else
            x(i) = (y(i) - U(i, i+1:n) * x(i+1:n)) / U(i, i);
        end
    end
end

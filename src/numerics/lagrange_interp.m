function y_eval = lagrange_interp(x_nodes, y_nodes, x_eval)
% LAGRANGE_INTERP Evaluacion del polinomio de interpolacion global de Lagrange.
%
% Sintaxis:
%   y_eval = lagrange_interp(x_nodes, y_nodes, x_eval)
%
% Entradas:
%   x_nodes - Vector de nodos x de soporte (n puntos).
%   y_nodes - Vector de valores y en los nodos.
%   x_eval  - Vector de puntos donde se evaluara el polinomio P_{n-1}(x).
%
% Salidas:
%   y_eval  - Valores evaluados en x_eval.
%
% Complejidad algoritmica:
%   - Tiempo: O(m * n^2), donde m = longitud(x_eval) y n = nodos.
%   - Espacio: O(1) auxiliar.
%
% Nota:
%   Para n > 8 se presenta el fenomeno de Runge si los nodos son equiespaciados.
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

    x_nodes = x_nodes(:);
    y_nodes = y_nodes(:);
    x_eval_orig_size = size(x_eval);
    x_eval = x_eval(:);

    % Filtrar NaNs
    valid = ~isnan(x_nodes) & ~isnan(y_nodes);
    x_nodes = x_nodes(valid);
    y_nodes = y_nodes(valid);

    n = length(x_nodes);
    if n < 1
        error('lagrange_interp:EmptyNodes', 'Se requiere al menos 1 nodo de interpolacion.');
    end
    if n == 1
        y_eval = repmat(y_nodes(1), size(x_eval));
        y_eval = reshape(y_eval, x_eval_orig_size);
        return;
    end

    m = length(x_eval);
    y_eval = zeros(m, 1);

    for k = 1:m
        xq = x_eval(k);
        if isnan(xq)
            y_eval(k) = NaN;
            continue;
        end

        s = 0;
        for i = 1:n
            % Calculo de la base polinomica L_i(xq)
            L_i = 1.0;
            for j = 1:n
                if j ~= i
                    denom = x_nodes(i) - x_nodes(j);
                    if abs(denom) < 1e-15
                        error('lagrange_interp:DuplicateNode', 'Nodos repetidos detectados en x_nodes.');
                    end
                    L_i = L_i * ((xq - x_nodes(j)) / denom);
                end
            end
            s = s + y_nodes(i) * L_i;
        end
        y_eval(k) = s;
    end

    y_eval = reshape(y_eval, x_eval_orig_size);
end

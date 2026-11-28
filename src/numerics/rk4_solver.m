function [t_grid, Y_grid] = rk4_solver(ode_func, t_span, y0, h)
% RK4_SOLVER Integrador numerico vectorial de Runge-Kutta de 4to Orden.
% Implementacion explicita desde cero sin dependencias de ode45/ode23.
%
% Sintaxis:
%   [t_grid, Y_grid] = rk4_solver(ode_func, t_span, y0, h)
%
% Entradas:
%   ode_func - Handle a la funcion de derivadas dydt = ode_func(t, y).
%   t_span   - Vector [t0, tf] con los limites de integracion temporal.
%   y0       - Vector columna o fila con las condiciones iniciales (d x 1).
%   h        - Tamano de paso temporal uniforme (h > 0).
%
% Salidas:
%   t_grid   - Vector columna de instantes temporales generados (M x 1).
%   Y_grid   - Matriz de estados integrados de tamano (M x d), donde cada
%              fila k corresponde al estado y(t_k).
%
% Precision y convergencia:
%   - Error de truncamiento local: O(h^5)
%   - Error de truncamiento global acumulado: O(h^4)
%   - Complejidad temporal: O( (tf - t0) / h * d )
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

    if h <= 0
        error('rk4_solver:InvalidStepSize', 'El tamano de paso h debe ser estrictamente positivo.');
    end
    if length(t_span) ~= 2 || t_span(2) <= t_span(1)
        error('rk4_solver:InvalidTimeSpan', 't_span debe ser un vector [t0, tf] con tf > t0.');
    end

    y0 = y0(:); % Asegurar vector columna
    if any(y0 < 0)
        error('rk4_solver:NegativePopulation', 'Las condiciones iniciales de poblacion no pueden ser negativas.');
    end
    if sum(y0) <= 0
        error('rk4_solver:ZeroPopulation', 'La suma total de la poblacion inicial debe ser estrictamente positiva.');
    end

    t0 = t_span(1);
    tf = t_span(2);
    d = length(y0);

    % Construccion de la malla temporal
    t_grid = (t0:h:tf)';
    if abs(t_grid(end) - tf) > 1e-12
        t_grid = [t_grid; tf];
    end

    num_steps = length(t_grid) - 1;
    Y_grid = zeros(num_steps + 1, d);
    Y_grid(1, :) = y0';

    % Bucle principal de integracion RK4
    for n = 1:num_steps
        t_n = t_grid(n);
        dt  = t_grid(n+1) - t_n;
        y_n = Y_grid(n, :)';

        % Evaluacion de las cuatro pendientes vectoriales
        k1 = ode_func(t_n, y_n);
        k2 = ode_func(t_n + 0.5 * dt, y_n + 0.5 * dt * k1);
        k3 = ode_func(t_n + 0.5 * dt, y_n + 0.5 * dt * k2);
        k4 = ode_func(t_n + dt, y_n + dt * k3);

        % Combinacion de Simpson 1/3 para el avance de estado
        y_next = y_n + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);

        % Salvaguarda fisica: las poblaciones no pueden ser negativas
        y_next(y_next < 0) = 0;

        Y_grid(n+1, :) = y_next';
    end
end

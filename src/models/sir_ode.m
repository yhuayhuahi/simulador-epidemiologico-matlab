function dydt = sir_ode(t, y, params)
% SIR_ODE Sistema de ecuaciones diferenciales ordinarias del modelo SIR clasico.
%
%   dS/dt = - beta_eff * S * I / N
%   dI/dt =   beta_eff * S * I / N - gamma * I
%   dR/dt =   gamma * I
%
% Sintaxis:
%   dydt = sir_ode(t, y, params)
%
% Entradas:
%   t      - Tiempo actual (dias).
%   y      - Vector de estado [S; I; R].
%   params - Estructura con campos:
%            .beta   - Tasa de transmision (dias^-1)
%            .gamma  - Tasa de recuperacion (dias^-1)
%            .N      - Poblacion total constante
%            .t_int  - (Opcional) Dia de inicio de intervencion (default: inf)
%            .alpha  - (Opcional) Factor de reduccion en [0, 1] (default: 1.0)
%
% Salida:
%   dydt   - Vector columna de derivadas [dS/dt; dI/dt; dR/dt].
%
% Complejidad algoritmica:
%   - Tiempo: O(1) operaciones elementales por evaluacion temporal.
%   - Espacio: O(1) memoria auxiliar.
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

    S = y(1);
    I = y(2);
    R = y(3);
    N = params.N;

    % Factor de intervencion (cuarentena o cierre de aulas)
    if isfield(params, 't_int') && isfield(params, 'alpha') && t >= params.t_int
        beta_eff = params.alpha * params.beta;
    else
        beta_eff = params.beta;
    end

    infection_rate = (beta_eff * S * I) / N;
    recovery_rate  = params.gamma * I;

    dS = -infection_rate;
    dI =  infection_rate - recovery_rate;
    dR =  recovery_rate;

    dydt = [dS; dI; dR];
end

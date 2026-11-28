function dydt = seir_ode(t, y, params)
% SEIR_ODE Sistema de ecuaciones diferenciales del modelo epidemiologico SEIR.
%
%   dS/dt = - beta_eff * S * I / N
%   dE/dt =   beta_eff * S * I / N - sigma * E
%   dI/dt =   sigma * E - gamma * I
%   dR/dt =   gamma * I
%
% Sintaxis:
%   dydt = seir_ode(t, y, params)
%
% Entradas:
%   t      - Tiempo actual (dias).
%   y      - Vector de estado [S; E; I; R].
%   params - Estructura con campos:
%            .beta   - Tasa de transmision (dias^-1)
%            .sigma  - Tasa de incubacion / progresion latente (dias^-1)
%            .gamma  - Tasa de recuperacion (dias^-1)
%            .N      - Poblacion total constante
%            .t_int  - (Opcional) Dia de intervencion
%            .alpha  - (Opcional) Factor de reduccion de beta
%
% Salida:
%   dydt   - Vector columna de derivadas [dS/dt; dE/dt; dI/dt; dR/dt].
%
% Complejidad algoritmica:
%   - Tiempo: O(1) operaciones elementales por evaluacion temporal.
%   - Espacio: O(1) memoria auxiliar.
%
% Autor: Yourdyy Yossimar Huayhua Hillpa
% Asignatura: Metodos Numericos (UNSA - EPIS)

    S = y(1);
    E = y(2);
    I = y(3);
    R = y(4);
    N = params.N;

    if isfield(params, 't_int') && isfield(params, 'alpha') && t >= params.t_int
        beta_eff = params.alpha * params.beta;
    else
        beta_eff = params.beta;
    end

    infection_rate   = (beta_eff * S * I) / N;
    progression_rate = params.sigma * E;
    recovery_rate    = params.gamma * I;

    dS = -infection_rate;
    dE =  infection_rate - progression_rate;
    dI =  progression_rate - recovery_rate;
    dR =  recovery_rate;

    dydt = [dS; dE; dI; dR];
end

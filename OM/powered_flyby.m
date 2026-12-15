function [deltaV_fb, h_p] = powered_flyby(vv_inf_i, vv_inf_f, id_P1)

% computes the propellant cost for a powered fly-by @ planet 1
%
% PROTOTYPE:
%  deltaV_fb = powered_flyby(vv_inf_i, vv_inf_f, id_P1)
%
% INPUT:
% vv_inf_i  [3x1]   [km/s]  initial excess velocity
% vv_inf_f  [3x1]   [km/s]  final excess velocity
% id_P1     [int]           planet's id according to uplanet
%
% OUTPUT:
% deltaV_fb [1x1]   [km/s]  propellant cost of the maneuver (norm)
% r_p       [1x1]   [km]    pericentre of fly-by
%
% CALLED FUNCTIONS:
%  astroConstants, pericenter
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 11-12-26: first version

    deltaV_fb = NaN;   % default: infeasible

    mu_P1 = astroConstants(10 + id_P1);  % planet's gravity constant
    r_P1  = astroConstants(20 + id_P1);  % planet's mean radius

    delta = acos(dot(vv_inf_i, vv_inf_f) / (norm(vv_inf_i) * norm(vv_inf_f)));

    f = @(r_p) pericenter(r_p, delta, vv_inf_i, vv_inf_f, mu_P1);

    h_min = 300;    % [km]
    r_min = r_P1 + h_min;
    r_max = 170 * r_P1;
    f_min = f(r_min);
    f_max = f(r_max);
    if ~isfinite(f_min) || ~isfinite(f_max) || f_min * f_max > 0
        r_p = NaN;
        return
    end

    r_p = fzero(f, [r_min, r_max]);

    if r_p <= r_P1
        warning('Pericenter lower than planet surface')
        r_p = NaN;
        return
    end

    h_p = r_p - r_P1;

    % entry hyperbola
    a_i   = - mu_P1 / norm(vv_inf_i)^2;
    e_i   = 1 + (r_p * norm(vv_inf_i)^2) / mu_P1;
    p_i   = a_i * (1 - e_i^2);
    v_p_i = sqrt(mu_P1 / p_i) * (1 + e_i);
    
    % exit hyperbola
    a_f   = - mu_P1 / norm(vv_inf_f)^2;
    e_f   = 1 + (r_p * norm(vv_inf_f)^2) / mu_P1;
    p_f   = a_f * (1 - e_f^2);
    v_p_f = sqrt(mu_P1 / p_f) * (1 + e_f);
    
    deltaV_fb = abs(v_p_f - v_p_i);
end

%% --- Auxiliary Functions ---

function F = pericenter(r_p, delta, vv_inf_i, vv_inf_f, mu_P)
% auxiliary function to solve pericenter equation
%
% PROTOTYPE:
%  F = pericenter(r_p, delta, vv_inf_i, vv_inf_f, mu_P)
%
% INPUT:
% r_p       [1x1]   [km]        radius of pericenter (to be determined)
% delta     [1x1]   [rad]       turning angle
% vv_inf_i  [3x1]   [km/s]      initial excess velocity
% vv_inf_f  [3x1]   [km/s]      final excess velocity
% mu_P      [1x1]   [km^3/s^2]  planet's gravity constant
%
% OUTPUT:
% F         [1x1]   [rad]       auxiliary function value
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 09-12-26: first version


    e_i = 1 + (r_p * norm(vv_inf_i)^2) / mu_P;
    e_f = 1 + (r_p * norm(vv_inf_f)^2) / mu_P;
    
    delta_i = 2 * asin(1 / e_i);
    delta_f = 2 * asin(1 / e_f);
    
    F = delta_i/2 + delta_f/2 - delta;
end
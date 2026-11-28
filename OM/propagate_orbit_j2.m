function [t, Y, orb] = propagate_orbit_j2(r0, v0, tspan, mu_E, J2, Re)

% numerical propagation of J2-perturbed orbit
%
% PROTOTYPE:
%  [t, Y, orb] = propagate_orbit_j2(r0, v0, tspan, mu_E, J2, Re)
%
% INPUT:
%   r0    [3x1] or [1x3]    initial position            [km]
%   v0    [3x1] or [1x3]    initial speed               [km/s]
%   tspan [nx1]             time vector for integration [s]
%   mu_E  [1x1]             gravitational parameter     [km^3/s^2]
%   J2    [1x1]             second zonal harmonic       [-]
%   Re    [1x1]             Earth radius                [km]
%
% OUTPUT:
%   t     [nx1]             time step vector            [s]
%   Y     [6x1]             state matrix [x, y, z, vx, vy, vz]
%   orb   [struct]          struct with orbital parameters (h, e, eps, vr, vt, q)
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 29-11-26: current version

y0 = [r0(:); v0(:)];

% ODE options
options = odeset('RelTol', 1e-13, 'AbsTol', 1e-14);

% Time integration using ode113
[t, Y] = ode113(@(t,y) ode_2bpj2(t, y, mu_E, J2, Re), tspan, y0, options);

if nargout > 2
    rh = Y(:, 1:3);
    vh = Y(:, 4:6);
    rhnorm = vecnorm(rh, 2, 2);
    vhnorm = vecnorm(vh, 2, 2);

    orb.h = cross(rh, vh, 2);
    orb.hnorm = vecnorm(orb.h, 2, 2);
    orb.eps = vhnorm.^2 / 2 - mu_E ./ rhnorm;
    orb.e = (1/mu_E) * cross(vh, orb.h, 2) - (rh ./ rhnorm);
    orb.enorm = vecnorm(orb.e, 2, 2);

    ur = rh ./ rhnorm;
    uh = orb.h ./ orb.hnorm;
    ut = cross(uh, ur, 2);

    orb.vr = dot(vh, ur, 2);
    orb.vt = dot(vh, ut, 2);
    orb.q  = dot(orb.e, orb.h, 2);
end
end
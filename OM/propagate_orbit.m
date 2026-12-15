function [t, ss, orb] = propagate_orbit(ss0, tspan, mu_E, J2, Re, drag)

% numerical propagation of J2 + atmospheric drag - perturbed orbit
%
% PROTOTYPE:
%  [t, ss, orb] = propagate_orbit(ss0, tspan, mu_E, J2, drag, Re)
%
% INPUT:
%   ss0   [6x1] or [1x6]    initial state               [km, km/s]
%   tspan [nx1]             time vector for integration [s]
%   mu_E  [1x1]             gravitational parameter     [km^3/s^2]
%   drag  [3x1]             atmospheric drag            [km/s^2]
%   J2    [1x1]             second zonal harmonic       [-]
%   Re    [1x1]             Earth radius                [km]
%   drag  [struct]          atmospheric drag parameters [-]
%
% OUTPUT:
%   t     [nx1]             time step vector            [s]
%   ss    [6x1]             state matrix [x, y, z, vx, vy, vz]
%   orb   [struct]          struct with orbital parameters (h, e, eps, vr, vt, q)
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 14-12-26: added drag coefficient
% 29-11-26: first version

if nargin < 4 || isempty(J2)
    J2 = 0;
end
if nargin < 5 || isempty(Re)
    Re = 0;
end
if nargin < 6
    drag = [];
end

% ODE options
options = odeset('RelTol', 1e-13, 'AbsTol', 1e-14);

% Time integration using ode113
[t, ss] = ode113(@(t, ss) ode_2bp(t, ss, mu_E, J2, Re, drag), tspan, ss0, options);

if nargout > 2
    rr = ss(:, 1:3);
    vv = ss(:, 4:6);
    r  = vecnorm(rr, 2, 2);
    v  = vecnorm(vv, 2, 2);

    orb.hh  = cross(rr, vv, 2);
    orb.h   = vecnorm(orb.hh, 2, 2);
    orb.eps = v.^2 / 2 - mu_E ./ r;
    orb.ee  = (1/mu_E) * cross(vv, orb.hh, 2) - (rr ./ r);
    orb.e   = vecnorm(orb.ee, 2, 2);

    ur = rr ./ r;
    uh = orb.hh ./ orb.h;
    ut = cross(uh, ur, 2);

    orb.vr = dot(vv, ur, 2);
    orb.vt = dot(vv, ut, 2);
    orb.q  = dot(orb.ee, orb.hh, 2);
end
end
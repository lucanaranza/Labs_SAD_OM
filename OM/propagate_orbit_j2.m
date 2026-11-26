function [t, Y, orb] = propagate_orbit_j2(r0, v0, tspan, mu_E, J2, Re)

% propagate_orbit_j2 numerical propagation of J2-perturbed orbit
% INPUTS:
%   r0    initial position [3x1] or [1x3] (km)
%   v0    initial speed [3x1] or [1x3] (km/s)
%   tspan time vector for integration (s)
%   mu_E  gravitational parameter (km^3/s^2)
%   J2    second zonal harmonic (-)
%   Re    Earth radius (km)
% OUTPUTS:
%   t     time step vector (s)
%   Y     state matrix [x, y, z, vx, vy, vz]
%   orb   struct with orbital parameters (h, e, eps, vr, vt, q)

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
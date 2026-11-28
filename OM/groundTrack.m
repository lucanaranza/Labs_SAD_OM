function [alpha, delta, long, lat] = groundTrack(r0, v0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re)

% plot the ground track of a space object
%
% PROTOTYPE:
%  [alpha, delta, long, lat] = groundTrack(r0, v0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re)
%
% INPUT:
% r0                [3x1]   initial position {rx0, ry0, rz0}'           [km]
% v0                [3x1]   initial velocity {vx0, vy0, vz0}'           [km/s]
% theta_G0          [1x1]   longitude of Greenwich at the initial time  [deg]
% tspan             [nx1]   vector of times                             [s]
% omega_E_deg_h     [1x1]   Earth's angular speed                       [deg/h]
% mu_E              [1x1]   Earth's gravity constant                    [km^3/s^2]
% J2                [1x1]   J2 perturbation                             [-]
% Re                [1x1]   Earth's radius                              [km]
%
% OUTPUT:
% alpha             [1x1]   right ascension                             [deg]
% delta             [1x1]   declination                                 [deg]
% long              [1x1]   longitude                                   [deg]
% lat               [1x1]   latitude                                    [deg]
%
% FUNCTIONS CALLED:
%  propagate_orbit, propagate_orbit_j2
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 29-11-26: current version

    if nargin < 7 || isempty(J2) || J2 == 0
        [T, Y] = propagate_orbit(r0, v0, tspan, mu_E);
    else
        [T, Y] = propagate_orbit_j2(r0, v0, tspan, mu_E, J2, Re);
    end
    
    x = Y(:,1);
    y = Y(:,2);
    z = Y(:,3);
    r_norm = sqrt(x.^2 + y.^2 + z.^2);
    
    % Declination
    delta = asin(z ./ r_norm);
    % Right ascension
    alpha = atan2(y, x);
    
    % Greenwich angle at every moment t
    omega_E_rad_s = omega_E_deg_h * (pi/180) / 3600;
    theta_G = theta_G0 + omega_E_rad_s * (T - T(1)); 
    
    % Latitude and Longitude [deg]
    lat = rad2deg(delta);
    lon = rad2deg(alpha - theta_G);
    long = wrapTo180(lon);
end
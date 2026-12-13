function [alpha, delta, lon, lat] = groundTrack(ss0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re, drag)

% plot the ground track of a space object
%
% PROTOTYPE:
%  [alpha, delta, long, lat] = groundTrack(r0, v0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re)
%
% INPUT:
% ss0               [6x1]   initial state                               [km, km/s]
% theta_G0          [1x1]   longitude of Greenwich at the initial time  [deg]
% tspan             [nx1]   vector of times                             [s]
% omega_E_deg_h     [1x1]   Earth's angular speed                       [deg/h]
% mu_E              [1x1]   Earth's gravity constant                    [km^3/s^2]
% J2                [1x1]   J2 perturbation                             [-]
% Re                [1x1]   Earth's radius                              [km]
% drag              [struct]atmospheric drag parameters                 [-]
%
% OUTPUT:
% alpha             [1x1]   right ascension                             [deg]
% delta             [1x1]   declination                                 [deg]
% lon               [1x1]   longitude                                   [deg]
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

if nargin < 8
    drag = [];
end

[t, ss] = propagate_orbit(ss0, tspan, mu_E, J2, Re, drag);

xx = ss(:, 1);
yy = ss(:, 2);
zz = ss(:, 3);
r  = sqrt(xx.^2 + yy.^2 + zz.^2);

% Declination
delta = asin(zz ./ r);
% Right ascension
alpha = atan2(yy, xx);

% Greenwich angle at every moment t
omega_E_rad_s = omega_E_deg_h * (pi/180) / 3600;
theta_G0 = deg2rad(theta_G0);
theta_G = theta_G0 + omega_E_rad_s * (t - t(1)); 

% Latitude and Longitude [deg]
lat = rad2deg(delta);
lon = wrapTo180(rad2deg(alpha - theta_G));
end
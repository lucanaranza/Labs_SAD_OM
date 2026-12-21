function [alpha, delta, lon, lat] = groundTrack(ss0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re, drag)

% plot the ground track of a space object
%
% PROTOTYPE:
% [alpha, delta, long, lat] = groundTrack(ss0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re, drag)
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
% alpha             [1x1]   right ascension                             [rad]
% delta             [1x1]   declination                                 [rad]
% lon               [1x1]   longitude                                   [rad]
% lat               [1x1]   latitude                                    [rad]
%
% FUNCTIONS CALLED:
%  propagate_orbit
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

if ~exist('J2','var') || isempty(J2)
    J2 = 0;
end

if ~exist('Re','var') || isempty(Re)
    Re = 0;
end

if ~exist('drag','var') || isempty(drag)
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
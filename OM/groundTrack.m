function [alpha, delta, long, lat] = groundTrack(r0, v0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re)

if nargin < 7 || isempty(J2) || J2 == 0
    [T, Y] = propagate_orbit(r0, v0, tspan, mu_E);
else
    [T, Y] = propagate_orbit_j2(r0, v0, tspan, mu_E, J2, Re);
end

x = Y(:,1);
y = Y(:,2);
z = Y(:,3);
r_norm = sqrt(x.^2 + y.^2 + z.^2);

%Declination
delta = asin(z ./ r_norm);
%Right ascension
alpha = atan2(y, x);

%Greenwich angle at every moment t
omega_E_rad_s = omega_E_deg_h * (pi/180) / 3600;
theta_G = theta_G0 + omega_E_rad_s * (T - T(1)); 

%Latitude and Longitude [deg]
lat = rad2deg(delta);
lon = rad2deg(alpha - theta_G);
long = wrapTo180(lon);
end
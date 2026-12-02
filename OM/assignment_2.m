%% Assignment 2

clear
clc

% Data
a = 0.69246456*1e4; % [km]
e = 0.0402;
i = deg2rad(39); 
OM = deg2rad(321);
om = deg2rad(345);
th = 0;
mu_E = astroConstants(13);
Re = astroConstants(23);
omega_E_deg_h = 360 / astroConstants(53); % [deg/h]

T = 2*pi*sqrt(a^3/mu_E);
tspan = 0 : 5*T;

theta_G0 = (18 + 56/60 + 56/3600) * omega_E_deg_h; % [deg] 

[rr0, vv0] = kep2car(a, e, i, OM, om, th, mu_E);
ss0 = [rr0; vv0];

%% Groud track of the nominal case

J2 = 0;

[alpha, delta, lon, lat] = groundTrack(ss0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re);

% Plot
figure('Name','Ground track')
image([-180,180],[90,-90],imread("EarthTexture.jpg"))
hold on
plot(lon,lat,'LineStyle','none','Marker','.')
plot(lon(1),lat(1),'Marker','o','LineWidth',3)
plot(lon(end),lat(end),'Marker','Square','LineWidth',3)
axis xy
grid on
xlabel('Longitude [deg]')
ylabel('Latitude [deg]')
legend('Groundtrack','Start','End')

%% Ground track of the perturbed case

J2 = astroConstants(33);

[alpha_p, delta_p, lon_p, lat_p] = groundTrack(ss0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re);

% Plot
figure('Name','Ground track in perturbed case')
image([-180,180],[90,-90],imread("EarthTexture.jpg"))
hold on
plot(lon_p,lat_p,'LineStyle','none','Marker','.')
plot(lon_p(1),lat_p(1),'Marker','o','LineWidth',3)
plot(lon_p(end),lat_p(end),'Marker','Square','LineWidth',3)
axis xy
grid on
xlabel('Longitude [deg]')
ylabel('Latitude [deg]')
legend('Groundtrack perturbed case','Start','End')

%% Propagation of the orbit with the assigned perturbations

[t, ss, orb] = propagate_orbit(ss0, tspan, mu_E, J2, Re);
%% Assignment 2

clear
clc

% Data
a = 0.69246456*1e4; % [km]
e = 0.0402; % [-]
i = deg2rad(39); % [rad]
OM = deg2rad(321); % [rad]
om = deg2rad(345); % [rad]
th = deg2rad(0); % [rad]
kep0 = [a; e; i; OM; om; th];

mu_E = astroConstants(13); % [km^3/s^2]
Re = astroConstants(23); % [km]
omega_E_deg_h = 360 / astroConstants(53); % [deg/h]

% Coefficients for atmospheric drag
drag.omega = omega_E_deg_h;
drag.cD = 2.1; % [-]
drag.A_M = 0.00125; % [m^2/kg]

T = 2*pi*sqrt(a^3/mu_E); % [s] 
tspan = linspace(0, 100*T, 10000); % [s]
options = odeset('RelTol', 1e-13, 'AbsTol', 1e-14);

theta_G0 = (18 + 56/60 + 56/3600) * omega_E_deg_h; % [deg] 

[rr0, vv0] = kep2car(a, e, i, OM, om, th, mu_E);
ss0 = [rr0; vv0];

%% Ground track of the nominal case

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

[alpha_p, delta_p, lon_p, lat_p] = groundTrack(ss0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re, drag);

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

%% Differences in max/min altitude at end of simulation for both cases
[~, ss_unp] = propagate_orbit(ss0, tspan, mu_E);
[t, ss_p] = propagate_orbit(ss0, tspan, mu_E, J2, Re, drag);

h_unp = vecnorm(ss_unp(:, 1:3), 2, 2) - Re;
h_p   = vecnorm(ss_p(:, 1:3), 2, 2) - Re;

mask = t >= t(end) - T; % last orbit (captures final decay)

fprintf('Unperturbed -> h_min: %.2f km | h_max: %.2f km\n', min(h_unp), max(h_unp));
fprintf('Perturbed -> h_min: %.2f km | h_max: %.2f km\n', min(h_p(mask)), max(h_p(mask)));

%% Propagation for both ode_2bp and ode_gauss
% Propagating ode_2bp 
tic;
[t_c, ss_c] = ode113(@(t, ss) ode_2bp(t, ss, mu_E, J2, Re, drag), tspan, ss0, options);
t_car_runs = toc;

% Propagating ode_gauss 
tic;
[t_g, kep_g] = ode113(@(t, kep) ode_gauss(t, kep, mu_E, J2, Re, drag), tspan, kep0, options);
t_gauss_runs = toc;

%% Relative Error Comparison (Cartesian vs. Gauss)
% Convert the Cartesian trajectory to Keplerian elements
N = length(tspan);
kep_c = zeros(N, 6);

for k = 1:N
    rr = ss_c(k, 1:3)';
    vv = ss_c(k, 4:6)';
    [ak, ek, inck, OMk, omk, thk] = car2kep(rr, vv, mu_E);
    kep_c(k, :) = [ak, ek, inck, OMk, omk, thk];
end

% Unwrap angular elements (OM, om, th) to match the continuous Gauss output
kep_c(:, 4:6) = unwrap(kep_c(:, 4:6));

err_a  = abs(kep_c(:,1) - kep_g(:,1)) / kep0(1);
err_e  = abs(kep_c(:,2) - kep_g(:,2));
err_i  = abs(kep_c(:,3) - kep_g(:,3)) / (2*pi);
err_OM = abs(kep_c(:,4) - kep_g(:,4)) / (2*pi);
err_om = abs(kep_c(:,5) - kep_g(:,5)) / (2*pi);
err_th = abs(kep_c(:,6) - kep_g(:,6)) / (2*pi);

% Plot relative errors on a log scale (and skip t = 0)
t_orb = tspan / T;
idx   = 2:length(tspan);

figure('Color', 'w', 'Position', [100 100 850 480]);
semilogy(t_orb(idx), err_a(idx),  'LineWidth', 1.2); hold on;
semilogy(t_orb(idx), err_e(idx),  'LineWidth', 1.2);
semilogy(t_orb(idx), err_i(idx),  'LineWidth', 1.2);
semilogy(t_orb(idx), err_OM(idx), 'LineWidth', 1.2);
semilogy(t_orb(idx), err_om(idx), 'LineWidth', 1.2);
semilogy(t_orb(idx), err_th(idx), 'LineWidth', 1.2);

grid on;
xlabel('Time [orbits]');
ylabel('Relative Error [-]');
title('Relative Error: Cartesian vs. Gauss Planetary Equations');

legend({ ...
    'a_e', ...
    'e_e', ...
    'i_e', ...
    '\Omega_e', ...
    '\omega_e', ...
    '\theta_e'}, ...
    'Location', 'southeast');

xlim([0, t_orb(end)]);
ylim([1e-15, 1e-7])
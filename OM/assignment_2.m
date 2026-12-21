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
J2 = astroConstants(33);

% Coefficients for atmospheric drag
drag.omega = omega_E_deg_h;
drag.cD = 2.1; % [-]
drag.A_M = 0.00125; % [m^2/kg]

T = 2*pi*sqrt(a^3/mu_E); % [s] 

%time span for groundTrack plots
tspan = linspace(0, 12*T, 20000); % 12 orbits [s]

%time span for elements propagation
tspan_prop = linspace(0, 180 * 86400, 30000); % 180 days [s]
options = odeset('RelTol', 1e-13, 'AbsTol', 1e-14);

theta_G0 = (18 + 50/60 + 56/3600) * omega_E_deg_h; % [deg] 

[rr0, vv0] = kep2car(a, e, i, OM, om, th, mu_E);
ss0 = [rr0; vv0];

%% Ground tracks
% Ground track of the nominal case

[alpha, delta, lon, lat] = groundTrack(ss0, theta_G0, tspan, omega_E_deg_h, mu_E);


% Ground track of the perturbed case

[alpha_p, delta_p, lon_p, lat_p] = groundTrack(ss0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re, drag);

%% Plots for ground tracks

figure('Name', 'Ground Track Comparison', 'Color', 'w')
image([-180, 180], [90, -90], imread("EarthTexture.jpg"))
hold on

h1 = plot(lon, lat, '.', 'Color', '#EDB120', 'MarkerSize', 6);
h2 = plot(lon_p, lat_p, '.', 'Color', 'r', 'MarkerSize', 6);
h3 = plot(lon(1), lat(1), 'mo', 'MarkerSize', 8, 'LineWidth', 2);
h4 = plot(lon(end), lat(end), 's',  'Color', '#EDB120', 'MarkerSize', 8, 'LineWidth', 2);
h5 = plot(lon_p(end), lat_p(end), 'rs', 'MarkerSize', 8, 'LineWidth', 2);

axis xy; grid on
xlabel('Longitude [deg]'); ylabel('Latitude [deg]')
title('Ground Track: Unperturbed vs. Perturbed (12 Orbits)')
legend([h1 h2 h3 h4 h5], ...
    {'Unperturbed', 'Perturbed (J_2 + Drag)', 'Start', 'End (Unperturbed)', 'End (Perturbed)'}, ...
    'Location', 'northeast')

%% Differences in max/min altitude at end of simulation for both cases
[~, ss_unp] = propagate_orbit(ss0, tspan, mu_E);
[t, ss_p] = propagate_orbit(ss0, tspan, mu_E, J2, Re, drag);

h_unp = vecnorm(ss_unp(:, 1:3), 2, 2) - Re;
h_p   = vecnorm(ss_p(:, 1:3), 2, 2) - Re;

mask = t >= t(end) - T; % last orbit (captures final decay)

fprintf('Unperturbed -> h_min: %.2f km | h_max: %.2f km\n', min(h_unp(mask)), max(h_unp(mask)));
fprintf('Perturbed -> h_min: %.2f km | h_max: %.2f km\n', min(h_p(mask)), max(h_p(mask)));

%% Propagation for both ode_2bp and ode_gauss
% Propagating ode_2bp 

tic;
[t_c, ss_c] = ode113(@(t, ss) ode_2bp(t, ss, mu_E, J2, Re, drag), tspan_prop, ss0, options);
t_car_runs = toc;

% Propagating ode_gauss 
tic;
[t_g, kep_g] = ode113(@(t, kep) ode_gauss(t, kep, mu_E, J2, Re, drag), tspan_prop, kep0, options);
t_gauss_runs = toc;

fprintf('Computation time: Cartesian: %.3f s | Gauss: %.3f s\n', t_car_runs, t_gauss_runs);
% with ode113 Cartesian 2x faster than Gauss with 15s total
% with ode45 Gauss 2x faster than Cartesian but 44s total

%fprintf('Cartesian: %d steps, %d fevals\n', ss_c.stats.nsteps, ss_c.stats.nfevals);
%fprintf('Gauss: %d steps, %d fevals\n', kep_g.stats.nsteps, kep_g.stats.nfevals);

%% Relative Error Comparison (Cartesian vs. Gauss)
% Convert the Cartesian trajectory to Keplerian elements
N = length(tspan_prop);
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

%% History of Keplerian Elements 
t_days = tspan_prop / 86400;

% Prepare data: [km, -, deg, deg, deg, deg]
Y_c = [kep_c(:,1:2), rad2deg(kep_c(:,3:6))];
Y_g = [kep_g(:,1:2), rad2deg(kep_g(:,3:6))];
ylabels = {'a [km]', 'e [-]', 'i [deg]', '\Omega [deg]', '\omega [deg]', '\theta [deg]'};

figure('Name', 'Keplerian Elements History', 'Color', 'w')
tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact')

for k = 1:6
    nexttile
    plot(t_days, Y_c(:,k), 'LineWidth', 1.2); hold on
    plot(t_days, Y_g(:,k), '--', 'LineWidth', 1.0)
    grid on
    xlabel('Time [days]')
    ylabel(ylabels{k})
    if k == 1, legend('Cartesian', 'Gauss', 'Location', 'northeast'); end
end
sgtitle('Evolution of Keplerian Elements (J_2 + Atmospheric Drag)')

%% Plots
% Plot relative errors on a log scale (and skip t = 0)
t_orb = tspan_prop / T;
idx = 2:length(tspan_prop);

figure(3)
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

%% 2D Orbit Decay
opt_decay = odeset('RelTol', 1e-12, 'AbsTol', 1e-13);
tspan_decay = linspace(0, 3.8*365.25*86400, 500);
[t_d, ss_d] = ode113(@(t, ss) ode_2bp(t, ss, mu_E, J2, Re, drag), tspan_decay, ss0, opt_decay);

% 6 snapshots from t = 0 to re-entry
idx = round(linspace(1, length(t_d), 6));
th_v = linspace(0, 2*pi, 300);
col = parula(length(idx) + 1); % +1 skips pale yellow on white background

figure('Name', '2D Orbit Decay', 'Color', 'w')
fill(Re*cos(th_v), Re*sin(th_v), [0.3 0.55 0.85], 'EdgeColor', 'k', 'DisplayName', 'Earth')
hold on

for j = 1:length(idx)
    k = idx(j);
    [ak, ek] = car2kep(ss_d(k, 1:3)', ss_d(k, 4:6)', mu_E);
    r = ak * (1 - ek^2) ./ (1 + ek * cos(th_v));
    plot(r .* cos(th_v), r .* sin(th_v), 'Color', col(j, :), 'LineWidth', 1.4, ...
        'DisplayName', sprintf('t = %.2f yr', t_d(k) / (365.25 * 86400)))
end

axis equal; grid on
xlabel('Perifocal x [km]'); ylabel('Perifocal y [km]')
title('Orbital Decay (J_2 + Drag)')
legend('Location', 'northeastoutside')

%% Sensitivity analysis

a_vec = linspace(a - a*0.5, a + a*0.5, 10);

i_vec = linspace(i - i*0.5, i + i*0.5, 10);

t_span = [0, 11*24*3600]; % da cambiare

h_min = 0; % Da scegliere

options = odeset('RelTol', 1e-6, 'AbsTol', 1e-6);

delta_e = zeros(length(a_vec), length(i_vec));
delta_i = zeros(length(a_vec), length(i_vec));

for ii = 1:length(a_vec)
    for jj = 1:length(i_vec)
        if a_vec(ii)*(1-e) < Re + h_min
            delta_e(ii,jj) = NaN;
            delta_i(ii,jj) = NaN;

        else
            [rr_ij, vv_ij] = kep2car(a_vec(ii), e, i_vec(jj), OM, om, th, mu_E);
            ss_0 = [rr_ij; vv_ij];
            [~, ss_ij] = ode113(@(t, ss) ode_2bp(t, ss, mu_E, J2, Re, drag), t_span, ss_0, options);

            [a_ij, e_ij, i_ij] = car2kep(ss_ij(end,1:3)', ss_ij(end,4:6)', mu_E);

            if a_ij*(1-e_ij) < Re + h_min
                delta_e(ii,jj) = NaN;
                delta_i(ii,jj) = NaN;

            else
                delta_e(ii,jj) = e_ij - e;
                delta_i(ii,jj) = rad2deg(i_ij - i_vec(jj));
            end
        end
    end
end

%% Real Data Analysis (JPL Horizons Ephemerides, 2020-2026)
files  = {'horizons_results_21574.txt', 'horizons_results_13969.txt'};
titles = {'ERS-1 (LEO, NORAD 21574)', 'TDRS 1 (GEO Graveyard, NORAD 13969)'};
wins   = [30, 65]; % Moving-average window [days]: 30d (LEO J2 oscillations), 65d for GEO

for k = 1:2
    % Load osculating Keplerian elements from JPL Horizons ephemeris file
    [~, jd, kep] = read_horizons(files{k}, mu_E);
    t_dt = datetime(jd, 'ConvertFrom', 'juliandate');

    % Extract orbital elements and convert angles from rad to deg
    a_r  = kep(:, 1);           % Semi-major axis [km]
    e_r  = kep(:, 2);           % Eccentricity [-]
    i_r  = rad2deg(kep(:, 3));  % Inclination [deg]
    OM_r = rad2deg(kep(:, 4));  % Right ascension of the ascending node [deg]
    om_r = rad2deg(kep(:, 5));  % Argument of pericentre [deg]

    % Apply moving-average filter to isolate secular/long-period trends in a and e
    a_filt = movmean(a_r, wins(k));
    e_filt = movmean(e_r, wins(k));

    % Insert NaNs at 360 -> 0 deg wrap-around transitions to avoid vertical plot artifacts
    OM_plot = OM_r;
    OM_plot([false; abs(diff(OM_plot)) > 180]) = NaN;
    om_plot = om_r;
    om_plot([false; abs(diff(om_plot)) > 180]) = NaN;

    % Plot orbital elements evolution
    fig = figure('Name', titles{k}, 'Color', 'w');
    tl  = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    % Semi-major axis
    ax1 = nexttile;
    plot(t_dt, a_r, 'Color', [0.75 0.75 0.75]); hold on
    plot(t_dt, a_filt, 'b', 'LineWidth', 1.4)
    grid on; ylabel('a [km]')
    if k == 2
        % Disable scientific-notation offset for readability on GEO altitude scale
        ax1.YAxis.Exponent = 0;
        ytickformat('%.1f')
    end

    % Eccentricity
    nexttile
    plot(t_dt, e_r, 'Color', [0.75 0.75 0.75]); hold on
    plot(t_dt, e_filt, 'b', 'LineWidth', 1.4)
    grid on; ylabel('e [-]')

    % Inclination
    nexttile
    plot(t_dt, i_r, 'b', 'LineWidth', 1.1)
    grid on; ylabel('i [deg]')

    % RAAN
    nexttile
    plot(t_dt, OM_plot, 'b', 'LineWidth', 1.1)
    grid on; ylabel('\Omega [deg]')
    if k == 1
        ylim([0 360]); yticks(0:90:360);
    end

    % Argument of pericentre
    nexttile
    plot(t_dt, om_plot, 'b', 'LineWidth', 1.1)
    grid on; ylabel('\omega [deg]')
    if k == 1
        ylim([0 360]); yticks(0:90:360);
    end

    % Place legend in empty 6th tile
    lgd = legend(ax1, 'Osculating', sprintf('%d-day mean', wins(k)), 'FontSize', 10);
    lgd.Layout.Tile = 6;

    title(tl, ['Real Orbital Elements Evolution (2020–2026): ', titles{k}])
end

%% Plot

figure('Name','Orbital stability map')
subplot(1,2,1)
h = heatmap(round(a_vec), round(rad2deg(i_vec)), delta_e', 'CellLabelColor', 'none');
h.Colormap = parula;
h.YDisplayData = flipud(h.YDisplayData);
h.MissingDataColor = [0.8 0.8 0.8];
h.XLabel = 'Initial semi-major axis [km]';
h.YLabel = 'Initial inclination [deg]';
h.Title  = '\Delta{e}';

%I think the plots might need to be left-right not down-up
%If not just remove ' from delta_i and delta_e

subplot(1,2,2)
h = heatmap(round(a_vec), round(rad2deg(i_vec)), delta_i', 'CellLabelColor', 'none');
h.Colormap = parula;
h.YDisplayData = flipud(h.YDisplayData);
h.MissingDataColor = [0.8 0.8 0.8];
h.XLabel = 'Initial semi-major axis [km]';
h.YLabel = 'Initial inclination [deg]';
h.Title  = '\Delta{i}';


clear
clc

% automatically add MATLAB functions to the path
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'MATLAB functions'));

% Data
mu_S = astroConstants(4);
mu_M = astroConstants(14);
r_M  = astroConstants(24);  % Mars' mean radius

mjd2000_i = date2mjd2000([2030,01,01,00,00,00]);
mjd2000_M = date2mjd2000([2045,01,01,00,00,00]);
mjd2000_f = date2mjd2000([2060,01,01,00,00,00]);

id_A = 539555;   % asteroid @ ephAsteroids
id_M = 4;        % Mars  @ uplanet    
id_E = 3;        % Earth @ uplanet

[kep_A, ~, ~] = ephAsteroids(mjd2000_i, id_A);
[kep_M, ~] = uplanet (mjd2000_M, id_M);
[kep_E, ~] = uplanet (mjd2000_f, id_E);

% period & sidereal period
T_A = (2*pi * sqrt(kep_A(1)^3 / mu_S)) / (24*3600);
T_M = (2*pi * sqrt(kep_M(1)^3 / mu_S)) / (24*3600);
T_E = (2*pi * sqrt(kep_E(1)^3 / mu_S)) / (24*3600);

T_AM = (T_A * T_M / abs(T_A - T_M));
T_ME = (T_M * T_E / abs(T_M - T_E));
T_EA = (T_E * T_A / abs(T_E - T_A));

%% Times of Flight

% Hohmann transfer from asteroid to Mars to estimate time of fly-by
a_t1 = 0.5 * (kep_A(1) + kep_M(1));
T_H1 = (pi * sqrt(a_t1^3 / mu_S)) / 86400;

% Hohmann transfer from Mars to Earth to estimate time of fly-by
a_t2 = 0.5 * (kep_M(1) + kep_E(1));
T_H2 = (pi * sqrt(a_t2^3 / mu_S)) / 86400;

ToF1_bounds = [0.15 * T_H1, 2.5 * T_H1];
ToF2_bounds = [0.25 * T_H2, 2.5 * T_H2];

mjd_start = date2mjd2000([2030, 01, 01, 00, 00, 00]);
mjd_end   = date2mjd2000([2060, 01, 01, 00, 00, 00]);

dt_dep = 10; % time step for departure (in how many days does it make a departure) [days]
dt_grid = 10; % mission cost function time step [days]

% Coarse scan over 2030-2060 
% (cached locally from a dt_dep and dt_grid of 10 days)
if isfile('scan_cache.mat')
    load('scan_cache.mat', 't1_dates', 'dv_min', 't1_best', 'tfb_best', 't2_best');
else
    [t1_dates, dv_min, t1_best, tfb_best, t2_best] = scan_launch_windows( ...
        id_A, id_M, id_E, mjd_start, mjd_end, ToF1_bounds, ToF2_bounds, dt_dep, dt_grid);
    save('scan_cache.mat', 't1_dates', 'dv_min', 't1_best', 'tfb_best', 't2_best');
end

%% --- NOMINAL TRAJECTORY ---
% Local optimization (fmincon + fminsearch) around the coarse-scan best window
w = 60; % local search box [days]

% Initial guess [t1; tfb; t2] from coarse scan
x0 = [date2mjd2000(t1_best); ...
    date2mjd2000(tfb_best); ...
    date2mjd2000(t2_best)];

lb = max(mjd_start, x0 - w); % lower bound for search -60 days
ub = min(mjd_end,   x0 + w); % upper bound for search +60 days

% Linear inequality constraints (A*x <= b)
% with at least 1 day of flight on each leg:
% Row 1:  t1 - tfb <= -1  -->  tfb >= t1  + 1
% Row 2: tfb - t2  <= -1  -->  t2  >= tfb + 1
A = [1, -1,  0;
     0,  1, -1];
b = [-1; -1];

% evaluates total Delta V at [x(1), x(2), x(3)]
cost_pt = @(x) mission_cost(id_A, id_M, id_E, ...
    mjd20002date(x(1)), mjd20002date(x(1)), ...
    mjd20002date(x(2)), mjd20002date(x(2)), ...
    mjd20002date(x(3)), mjd20002date(x(3)), 1, false);

% options for fmincon search
opts_opt = optimoptions('fmincon', ...
    'Algorithm', 'sqp', ...
    'Display', 'off', ...
    'OptimalityTolerance', 1e-8, ...
    'StepTolerance', 1e-8);

warning('off', 'all');

% fmincon
[x_opt, ~, exitflag] = fmincon(cost_pt, x0, A, b, [], [], lb, ub, [], opts_opt);

% fminsearch
obj_nm = @(x) fillmissing(cost_pt(x), 'constant', 1e6) + 1e6 * (any(x < lb) || any(x > ub));
x_opt  = fminsearch(obj_nm, x_opt, optimset('TolX', 1e-6, 'TolFun', 1e-6, 'MaxFunEvals', 1000));

warning('on', 'all');

t1_r  = mjd20002date(x_opt(1));
tfb_r = mjd20002date(x_opt(2));
t2_r  = mjd20002date(x_opt(3));
[DeltaV_opt, DELTAV, DELTAT, h_p, VV_INF] = mission_cost( ...
    id_A, id_M, id_E, t1_r, t1_r, tfb_r, tfb_r, t2_r, t2_r, 1, false);

delta_v1    = DELTAV(1, :)';
deltaV_fb   = DELTAV(2, :)';
delta_v2    = DELTAV(3, :)';
t1_opt      = DELTAT(1, :)';
tfb_opt     = DELTAT(2, :)';
t2_opt      = DELTAT(3, :)';
vv_inf_i    = VV_INF(1, :)';
vv_inf_f    = VV_INF(2, :)';

% Find Keplerian parameters of the orbits
mjd2000_t1  = date2mjd2000(t1_opt);
mjd2000_tfb = date2mjd2000(tfb_opt);
mjd2000_t2  = date2mjd2000(t2_opt);
[kep_A, ~, ~] = ephAsteroids(mjd2000_t1, id_A);
[kep_M, ~] = uplanet(mjd2000_tfb, id_M);
[kep_E, ~] = uplanet(mjd2000_t2, id_E);

% Find cartesian parameters of departure, arrival, fly-by position
[rr_A, vv_A] = kep2car(kep_A(1), kep_A(2), kep_A(3), kep_A(4), kep_A(5), kep_A(6), mu_S);
[rr_M, vv_M] = kep2car(kep_M(1), kep_M(2), kep_M(3), kep_M(4), kep_M(5), kep_M(6), mu_S);
[rr_E, vv_E] = kep2car(kep_E(1), kep_E(2), kep_E(3), kep_E(4), kep_E(5), kep_E(6), mu_S);

% Propagate trajectories
ss_AM0 = [rr_A; vv_A + delta_v1]';
ss_ME0 = [rr_M; vv_M + vv_inf_f]';
tspan_AM = 0 : 100 : (mjd2000_tfb - mjd2000_t1 )*24*3600;
tspan_ME = 0 : 100 : (mjd2000_t2  - mjd2000_tfb)*24*3600;
[~, ss_AM, ~] = propagate_orbit(ss_AM0, tspan_AM, mu_S);
[~, ss_ME, ~] = propagate_orbit(ss_ME0, tspan_ME, mu_S);
ss_AM = ss_AM';
ss_ME = ss_ME';

% orbital parameters of the interplanetary legs
[a1, e1, i1, OM1, om1, ~] = car2kep(ss_AM0(1:3), ss_AM0(4:6), mu_S);
[a2, e2, i2, OM2, om2, ~] = car2kep(ss_ME0(1:3), ss_ME0(4:6), mu_S);

fprintf('\n--- Leg 1 (AM0) ---\n');
fprintf('  a  = %.4f km\n', a1);
fprintf('  e  = %.6f\n', e1);
fprintf('  i  = %.4f deg\n', rad2deg(i1));
fprintf('  OM = %.4f deg\n', rad2deg(OM1));
fprintf('  om = %.4f deg\n', rad2deg(om1));

fprintf('\n--- Leg 2 (ME0) ---\n');
fprintf('  a  = %.4f km\n', a2);
fprintf('  e  = %.6f\n', e2);
fprintf('  i  = %.4f deg\n', rad2deg(i2));
fprintf('  OM = %.4f deg\n', rad2deg(OM2));
fprintf('  om = %.4f deg\n', rad2deg(om2));

%% Plots
% Plot of nominal trajectories

figure('Name', 'Heliocentric trajectories')
h1 = plotOrbit(kep_A(1), kep_A(2), kep_A(3), kep_A(4), kep_A(5), 0, 2*pi, 0.01, mu_S);
hold on
h2 = plotOrbit(kep_M(1), kep_M(2), kep_M(3), kep_M(4), kep_M(5), 0, 2*pi, 0.01, mu_S);
h3 = plotOrbit(kep_E(1), kep_E(2), kep_E(3), kep_E(4), kep_E(5), 0, 2*pi, 0.01, mu_S);
plot3(rr_A(1, 1), rr_A(2, 1), rr_A(3, 1), 'o', 'LineWidth', 1.5, 'Color', h1.Color);
plot3(rr_M(1, :), rr_M(2, :), rr_M(3, :), 'o', 'LineWidth', 1.5, 'Color', h2.Color);
plot3(rr_E(1, :), rr_E(2, :), rr_E(3, :), 'o', 'LineWidth', 1.5, 'Color', h3.Color);
plot3(0, 0, 0, '*', 'MarkerSize', 12, 'Color', 'y')
plot3(ss_AM(1, :), ss_AM(2, :), ss_AM(3, :), '--', 'LineWidth', 1.5);
plot3(ss_ME(1, :), ss_ME(2, :), ss_ME(3, :), '--', 'LineWidth', 1.5);
legend('Asteroid','Mars','Earth','Departure','Fly-by','Arrival', 'Sun', 'T1', 'T2')
title('Heliocentric trajectories')

% plot of the hyperbola
r_p   = r_M + h_p;
rr_p  = [r_p 0 0]';

a_i   = - mu_M / norm(vv_inf_i)^2;
e_i   = 1 + (r_p * norm(vv_inf_i)^2) / mu_M;
p_i   = a_i * (1 - e_i^2);
v_p_i = sqrt(mu_M / p_i) * (1 + e_i);
a_f   = - mu_M / norm(vv_inf_f)^2;
e_f   = 1 + (r_p * norm(vv_inf_f)^2) / mu_M;
p_f   = a_f * (1 - e_f^2);
v_p_f = sqrt(mu_M / p_f) * (1 + e_f);

ss0_i = [rr_p; [0, v_p_i, 0]'];
ss0_f = [rr_p; [0, v_p_f, 0]'];

% time inside Mars' SOI
r_SOI = 170.0 * r_M;
theta_f = acos(1 / e_f * (a_f * (1-e_f^2) / r_SOI - 1));
E_f = 2 * atanh(sqrt((e_f-1)/(e_f+1)) * tan(theta_f/2));
M_f = e_f * sinh(E_f) - E_f;
t_f = M_f * sqrt(-a_f^3 / mu_M);

theta_i = acos(1 / e_i * (a_i * (1-e_i^2) / r_SOI - 1));
E_i = 2 * atanh(sqrt((e_i-1)/(e_i+1)) * tan(theta_i/2));
M_i = e_i * sinh(E_i) - E_i;
t_i = M_i * sqrt(-a_i^3 / mu_M);
t_fb = t_i + t_f;

tspan_i = 0 : -1 : -t_i;
tspan_f = 0 :  1 :  t_f;

[~, ss_i, ~] = propagate_orbit(ss0_i, tspan_i, mu_M);
[~, ss_f, ~] = propagate_orbit(ss0_f, tspan_f, mu_M);
ss_i = ss_i';
ss_f = ss_f';

figure('Name', 'Nominal Fly-By')
plot3(rr_p(1), rr_p(2), rr_p(3), 'o')
hold on
grid on
axis equal
[X, Y, Z] = sphere(100);
surf(r_M*X, r_M*Y, r_M*Z, ...
    'FaceColor', [0.76 0.27 0.05], 'EdgeColor', 'none')
axis equal                  
camlight
lighting none
plot3(ss_f(1, :), ss_f(2, :), ss_f(3, :), 'LineWidth', 1.5)
plot3(ss_i(1, :), ss_i(2, :), ss_i(3, :), 'LineWidth', 1.5)
view(2)
lim = 5 * r_M;
xlim([-lim, lim]); ylim([-lim, lim]);
xlabel('x [km]'); ylabel('y [km]');
title('Nominal Mars Fly-By Hyperbola')
legend('Pericentre', 'Mars', 'Outgoing hyperbola', 'Incoming hyperbola', 'Location', 'best')

% Save nominal fly-by outputs before Unexpected PGA overwrites them
h_p_nom   = h_p;
r_p_nom   = r_p;
t_fb_nom  = t_fb;
ratio_nom = norm(deltaV_fb) / norm(vv_inf_f - vv_inf_i);

%% Plot for scan window

figure('Name', 'Launch Windows (2030-2060)')
plot(t1_dates, dv_min, 'LineWidth', 1.2)
hold on
[dv_best, idx_best] = min(dv_min, [], 'omitnan');
plot(t1_dates(idx_best), dv_best, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 7)
ylim([floor(dv_best) - 1, dv_best + 10])
grid on
xlabel('Departure Date')
ylabel('min \Delta v_tot')
title('Minimum mission \Delta v vs. Departure Date')
legend('min \Delta v_tot', 'Optimal window')

%% --- Unexpected PGA ---
h_p = 1.3 * h_p;
r_p = r_M + h_p;

theta_i = acos(1 / e_i * (a_i * (1-e_i^2) / r_SOI - 1));
E_i = 2 * atanh(sqrt((e_i-1)/(e_i+1)) * tan(theta_i/2));
M_i = e_i * sinh(E_i) - E_i;
t_i = M_i * sqrt(-a_i^3 / mu_M);

vv_inf_i = squeeze(vv_inf_i);
a_i   = - mu_M / norm(vv_inf_i)^2;
e_i   = 1 + (r_p * norm(vv_inf_i)^2) / mu_M;
p_i   = a_i * (1 - e_i^2);
v_p_i = sqrt(mu_M / p_i) * (1 + e_i);

rr_p = [r_p 0 0]';

dv = sign(norm(vv_inf_f) - norm(vv_inf_i)) * norm(deltaV_fb);
v_p_f = v_p_i + dv;

a_f = 1 / (2/r_p - v_p_f^2/mu_M);
e_f = 1 - r_p/a_f;
v_inf_f = sqrt(-mu_M / a_f);

delta_i = asin(1/e_i);
delta_f = asin(1/e_f);
delta   = delta_i + delta_f; % total turn angle

uu = cross(vv_inf_i, vv_inf_f) / norm(cross(vv_inf_i, vv_inf_f));      

vv_inf_f = v_inf_f * Rodrigues(vv_inf_i/norm(vv_inf_i), uu, delta);

VV_f = vv_inf_f + vv_M;

% orbital parameters of the off-nominal hyperbola
fprintf('\n--- Off-nominal fly-by hyperbola ---\n');
fprintf('  a = %.4f km\n', a_f);
fprintf('  e = %.6f\n', e_f);
fprintf('  delta_f = %.4f deg\n', rad2deg(delta_f));
fprintf('  delta   = %.4f deg\n', rad2deg(delta));
fprintf('  vv_inf_f = [%.4f, %.4f, %.4f] km/s\n', vv_inf_f(1), vv_inf_f(2), vv_inf_f(3));
fprintf('  h_p = %.4f km\n', h_p);
fprintf('  r_p = %.4f km\n', r_p);

%% Plots of the off-nominal case

% Plot of the hyperbola
r_SOI = 170.0 * r_M;
theta_f = acos(1 / e_f * (a_f * (1-e_f^2) / r_SOI - 1));
E_f = 2 * atanh(sqrt((e_f-1)/(e_f+1)) * tan(theta_f/2));
M_f = e_f * sinh(E_f) - E_f;
t_f = M_f * sqrt(-a_f^3 / mu_M);

ss0_i = [rr_p; [0, v_p_i, 0]'];
ss0_f = [rr_p; [0, v_p_f, 0]'];

t_fb = t_i + t_f;
tspan_i = 0 : -1 : -t_i;
tspan_f = 0 :  1 :  t_f;     

[~, ss_i, ~] = propagate_orbit(ss0_i, tspan_i, mu_M);
[~, ss_f, ~] = propagate_orbit(ss0_f, tspan_f, mu_M);
ss_i = ss_i';
ss_f = ss_f';

figure('Name', 'Failed Fly-By')
plot3(rr_p(1), rr_p(2), rr_p(3), 'o')
hold on
grid on
[X, Y, Z] = sphere(100);
surf(r_M*X, r_M*Y, r_M*Z, ...
    'FaceColor', [0.76 0.27 0.05], 'EdgeColor', 'none')
plot3(ss_f(1, :), ss_f(2, :), ss_f(3, :), 'LineWidth', 1.5)
plot3(ss_i(1, :), ss_i(2, :), ss_i(3, :), 'LineWidth', 1.5)
axis equal                  
camlight
lighting none
xlabel('x [km]'), ylabel('y [km]'), zlabel('z [km]')
view(2)
lim = 5 * r_M;
xlim([-lim, lim]); ylim([-lim, lim]);
title('Off-Nominal (Failed) Mars Fly-By Hyperbola')
legend('Pericentre', 'Mars', 'Outgoing hyperbola', 'Incoming hyperbola', 'Location', 'best')

% Plot of the interplanetary trajectory
ss0 = [rr_M; VV_f];
tf  = (mjd2000_t2 - mjd2000_tfb)*(24*3600);
tspan = 0 : 100  :tf;

[t, ss, orb] = propagate_orbit(ss0, tspan, mu_S);

rr_sc = ss(end,1:3);

distance = norm(rr_E - rr_sc');

% orbital parameters of the new 2 leg
[a2_f, e2_f, i2_f, OM2_f, om2_f, ~] = car2kep(ss0(1:3), ss0(4:6), mu_S);

fprintf('\n--- Leg 2 (failed fly-by) ---\n');
fprintf('  a  = %.4f km\n', a2_f);
fprintf('  e  = %.6f\n', e2_f);
fprintf('  i  = %.4f deg\n', rad2deg(i2_f));
fprintf('  OM = %.4f deg\n', rad2deg(OM2_f));
fprintf('  om = %.4f deg\n', rad2deg(om2_f));

fprintf('\n--- trajectory error ---\n');
fprintf('  delta_a  = %.4f km\n', a2_f - a2);
fprintf('  delta_e  = %.6f\n', e2_f - e2);
fprintf('  delta_i  = %.4f deg\n', rad2deg(i2_f - i2));
fprintf('  delta_OM = %.4f deg\n', rad2deg(OM2_f - OM2));
fprintf('  delta_om = %.4f deg\n', rad2deg(om2_f - om2));

%% Final clean summary
fprintf('\nSUBMISSION VALUES\n');
fprintf('%-30s %.4f MJD2000\n', 'Departure epoch:',          x_opt(1));
fprintf('%-30s %.4f MJD2000\n', 'Fly-by epoch:',             x_opt(2));
fprintf('%-30s %.4f MJD2000\n', 'Arrival epoch:',            x_opt(3));
fprintf('%-30s %.3f km/s\n',    'Total Delta V:',            DeltaV_opt);
fprintf('%-30s %.2f km\n',      'Fly-by pericentre radius:', r_p_nom);
fprintf('%-30s %.3f h\n',       'Time inside Mars SOI:',     t_fb_nom / 3600);
fprintf('%-30s %.4f [-]\n',     'DeltaV_ga / DeltaV_fb:',    ratio_nom);

fprintf('\nOPTIMAL SOLUTION (fmincon + fminsearch)\n');
fprintf('%-30s %.3f km/s\n',    'Minimum Delta V:',          DeltaV_opt);
fprintf('%-30s %.3f km/s\n',    'Departure Delta V:',        norm(DELTAV(1, :)));
fprintf('%-30s %.4f km/s\n',    'Powered manoeuvre Delta V:', DELTAV(2, 2));
fprintf('%-30s %.3f km/s\n',    'Arrival Delta V:',          norm(DELTAV(3, :)));
fprintf('%-30s %04d-%02d-%02d %02d:%02d:%02.0f\n', 'Departure:', DELTAT(1, :));
fprintf('%-30s %04d-%02d-%02d %02d:%02d:%02.0f\n', 'Fly-By:',    DELTAT(2, :));
fprintf('%-30s %04d-%02d-%02d %02d:%02d:%02.0f\n', 'Arrival:',   DELTAT(3, :));
fprintf('%-30s %.3f km\n',      'Pericentre altitude:',      h_p_nom);

%% Failed PGA comparison
figure('Name', 'Failed PGA - Heliocentric Comparison')
h1 = plotOrbit(kep_A(1), kep_A(2), kep_A(3), kep_A(4), kep_A(5), 0, 2*pi, 0.01, mu_S);
hold on; grid on
h2 = plotOrbit(kep_M(1), kep_M(2), kep_M(3), kep_M(4), kep_M(5), 0, 2*pi, 0.01, mu_S);
h3 = plotOrbit(kep_E(1), kep_E(2), kep_E(3), kep_E(4), kep_E(5), 0, 2*pi, 0.01, mu_S);
plot3(rr_A(1), rr_A(2), rr_A(3), 'o', 'LineWidth', 1.5, 'Color', h1.Color);
plot3(rr_M(1), rr_M(2), rr_M(3), 'o', 'LineWidth', 1.5, 'Color', h2.Color);
plot3(rr_E(1), rr_E(2), rr_E(3), 'o', 'LineWidth', 1.5, 'Color', h3.Color);
plot3(0, 0, 0, 'o', 'MarkerSize', 8, 'MarkerFaceColor', [1 0.8 0], 'MarkerEdgeColor', 'k');
plot3(ss_AM(1, :), ss_AM(2, :), ss_AM(3, :), '--', 'LineWidth', 1.5, 'Color', h1.Color);
plot3(ss_ME(1, :), ss_ME(2, :), ss_ME(3, :), '-',  'LineWidth', 1.5, 'Color', h2.Color);
plot3(ss(:, 1), ss(:, 2), ss(:, 3), '--', 'LineWidth', 1.6, 'Color', [0.49 0.18 0.56]);
plot3(rr_sc(1), rr_sc(2), rr_sc(3), 'x', 'MarkerSize', 9, 'LineWidth', 2, 'Color', [0.49 0.18 0.56]);
view(2); axis equal
xlabel('x [km]'); ylabel('y [km]');
title('Heliocentric trajectories: Nominal vs. Failed PGA')
legend('Asteroid', 'Mars', 'Earth', 'Departure', 'Fly-by', 'Arrival (Earth)', ...
    'Sun', 'T1', 'T2 (Nominal)', 'T2 (Failed PGA)', 'S/C @ nominal arrival', ...
    'Location', 'northeastoutside')

% Zoom around Earth at nominal arrival epoch (makes miss distance readable)
miss_dist = norm(rr_E - rr_sc');
figure('Name', 'Failed PGA - Arrival Zoom')
plotOrbit(kep_E(1), kep_E(2), kep_E(3), kep_E(4), kep_E(5), 0, 2*pi, 0.001, mu_S);
hold on; grid on
plot3(ss_ME(1, :), ss_ME(2, :), ss_ME(3, :), '-',  'LineWidth', 1.5, 'Color', h2.Color);
plot3(ss(:, 1), ss(:, 2), ss(:, 3), '--', 'LineWidth', 1.6, 'Color', [0.49 0.18 0.56]);
plot3(rr_E(1), rr_E(2), rr_E(3), 'o', 'MarkerSize', 8, 'LineWidth', 1.5, 'Color', h3.Color);
plot3(rr_sc(1), rr_sc(2), rr_sc(3), 'x', 'MarkerSize', 9, 'LineWidth', 2, 'Color', [0.49 0.18 0.56]);
view(2); axis equal
pad = max(1.5 * miss_dist, 1e6);
xlim([rr_E(1) - pad, rr_E(1) + pad]);
ylim([rr_E(2) - pad, rr_E(2) + pad]);
xlabel('x [km]'); ylabel('y [km]');
title(sprintf('Arrival Zoom (Miss distance = %.2e km)', miss_dist))
legend('Earth orbit', 'T2 (Nominal)', 'T2 (Failed PGA)', 'Earth @ arrival', 'S/C @ arrival', ...
    'Location', 'best')
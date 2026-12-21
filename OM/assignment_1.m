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

dt_dep = 25; % time step for departure (in how many days does it make a departure) [days]
dt_grid = 30; % mission cost function time step [days]

% Coarse scan over 2030-2060
[t1_dates, dv_min, t1_best, tfb_best, t2_best] = scan_launch_windows( ...
    id_A, id_M, id_E, mjd_start, mjd_end, ToF1_bounds, ToF2_bounds, dt_dep, dt_grid);

% Local refinement (+/- 40 days, dt = 2 days), prints only the best case
w = 40; % +- days for local refining
t1_c = date2mjd2000(t1_best);
tfb_c = date2mjd2000(tfb_best);
t2_c = date2mjd2000(t2_best);

t1_min = mjd20002date(t1_c  - w); % min t1 for local refining
t1_max = mjd20002date(t1_c  + w); % max t1 for local refining
tfb_min = mjd20002date(tfb_c - w); % min tfb for local refining
tfb_max = mjd20002date(tfb_c + w); % max tfb for local refining
t2_min = mjd20002date(t2_c  - w); % min t2 for local refining
t2_max = mjd20002date(t2_c  + w); % max t2 for local refining
dt = 2 ; % time step for local refining [days]

%% --- NOMINAL TRAJECTORY ---

[DeltaV_opt, DELTAV, DELTAT, h_p, VV_INF] = mission_cost(id_A, id_M, id_E, t1_min, t1_max, tfb_min, tfb_max, t2_min, t2_max, dt);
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
t_fb = t_i + t_f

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
delta   = delta_i + delta_f;                  % total turn angle

uu = cross(vv_inf_i, vv_inf_f) / norm(cross(vv_inf_i, vv_inf_f));      

vv_inf_f = v_inf_f * Rodrigues(vv_inf_i/norm(vv_inf_i), uu, delta);

VV_f = vv_inf_f + vv_M;

%% Plots of the off-nominal case

% Plot of the hyperbola
r_SOI = 170.0 * r_M;
theta_f = acos(1 / e_f * (a_f * (1-e_f^2) / r_SOI - 1));
E_f = 2 * atanh(sqrt((e_f-1)/(e_f+1)) * tan(theta_f/2));
M_f = e_f * sinh(E_f) - E_f;
t_f = M_f * sqrt(-a_f^3 / mu_M);


ss0_i = [rr_p; [0, v_p_i, 0]'];
ss0_f = [rr_p; [0, v_p_f, 0]'];

t_fb = t_i + t_f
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


% Plot of the interplanetary trajectory
ss0 = [rr_M; VV_f];
tf = (mjd2000_t2 - mjd2000_tfb)*(24*3600);
tspan = 0:100:tf;

[t, ss, orb] = propagate_orbit(ss0, tspan, mu_S);

rr_sc = ss(end,1:3);

distance = abs(rr_E - rr_sc');

%%

figure()
plot3(ss(:,1),ss(:,2),ss(:,3),'--','LineWidth',1.5);
hold on
h1 = plotOrbit(kep_A(1), kep_A(2), kep_A(3), kep_A(4), kep_A(5), 0, 2*pi, 0.1, mu_S);
h2 = plotOrbit(kep_M(1), kep_M(2), kep_M(3), kep_M(4), kep_M(5), 0, 2*pi, 0.1, mu_S);
h3 = plotOrbit(kep_E(1), kep_E(2), kep_E(3), kep_E(4), kep_E(5), 0, 2*pi, 0.1, mu_S);
plot3(ss_AM(1,:),ss_AM(2,:),ss_AM(3,:),'LineWidth',1.5);
plot3(ss_ME(1,:),ss_ME(2,:),ss_ME(3,:),'LineWidth',1.5);
legend('failed PGA', 'asteroid', 'mars', 'earth', 'first arc', 'second arc')


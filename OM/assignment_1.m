clear
clc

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

[kep_A, mass_A, M_A] = ephAsteroids(mjd2000_i, id_A);
[kep_M, ~] = uplanet (mjd2000_M, id_M);
[kep_E, ~] = uplanet (mjd2000_f, id_E);

figure('Name','Heliocentric trajectories')
h = plotOrbit(kep_A(1), kep_A(2), kep_A(3), kep_A(4), kep_A(5), 0, 2*pi, 0.1, mu_S);
hold on
h = plotOrbit(kep_M(1), kep_M(2), kep_M(3), kep_M(4), kep_M(5), 0, 2*pi, 0.1, mu_S);
h = plotOrbit(kep_E(1), kep_E(2), kep_E(3), kep_E(4), kep_E(5), 0, 2*pi, 0.1, mu_S);
grid on
legend('Asteroid','Mars','Earth')


% period & sidereal period
T_A = (2*pi * sqrt(kep_A(1)^3 / mu_S)) / (24*3600);
T_M = (2*pi * sqrt(kep_E(1)^3 / mu_S)) / (24*3600);
T_E = (2*pi * sqrt(kep_E(1)^3 / mu_S)) / (24*3600);

T_AM = (T_A * T_M / abs(T_A - T_M)) / (24*3600);
T_ME = (T_M * T_E / abs(T_M - T_E)) / (24*3600);
T_EA = (T_E * T_A / abs(T_E - T_A)) / (24*3600);

% it repeats itself after 3 years circa

%% Times of Flight

% Hohmann transfer from asteroid to Mars to estimate time of fly-by
a_t = kep_A(1)/2 + kep_M(1)/2;
t_t = 2*pi*sqrt(a_t^3/mu_S)           % 3 years circa

% for Mars-Earth we assume 1 year as TOF

dt = 1/24;    % [days]

t1_min  = [2033,02,10,00,00,00];
t1_max  = [2033,02,11,00,00,00];

tfb_min = [2034,08,14,00,00,00];
tfb_max = [2034,08,15,00,00,00];

t2_min  = [2035,09,21,00,00,00];
t2_max  = [2035,09,22,00,00,00];

mission_cost(id_A, id_M, id_E, t1_min, t1_max, tfb_min, tfb_max,t2_min, t2_max, dt)

% mjd2000_i = date2mjd2000([2033,02,10,19,00,00]);
% mjd2000_M = date2mjd2000([2034,08,14,00,00,00]);
% mjd2000_f = date2mjd2000([2035,09,21,03,00,00]);




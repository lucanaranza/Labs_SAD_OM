clear; clc; close all;
% Group 39 - SAD Main Script Matlab - Revised 18/11/2026 %

%% Orbit parameters and environment
% 1) Input Parameters: Keplerian elements 
h = 1629E3;             % [m]   Altitude
e = 0.01;               % []    Eccentricity
i = deg2rad(45);        % [rad] Inclination
RAAN = deg2rad(0);      % [rad] Right Ascension of ascending node
AOP = deg2rad(0);       % [rad] Argument of Periapsis
theta_0 = deg2rad(0); % [rad] True anomaly at t=0s

% 1.1) Launcher Input parameters
omega_0 = [0.03; 0.07; 0.05];   % [rad/s] Initial Angular Rates

% 2) Constant Parameters: 
G = 6.67E-11;               % [m^3/(kg*s^2)] Gravitational Constant
c = 3E8;                    % [m/s] Speed of Light in Vacuum
J_s = 1358;                 % [W/m^2] Jsun @ 1AU
R_e = 6371E3;               % [m]Earth's radius 
r_s = 1.496E11;             % [m] Distance SUN-EARTH 1AU
M_e = 5.97E24;              % [kg]
mu_e = G*M_e;               % [m^3/s^2] Reduced Mass = G * Earth's Mass
epsilon = deg2rad(23.45);   % [rad] Inclination of Earth's Rotation Axis
tilt_mag = deg2rad(11.5);   % [rad] Inclination of Magnetic North Pole wrt Geographic North Pole
T_e = 23*60*60 + 56*60 + 4; % [s] Earth Sidereal Period
T_s = 365.25 * 24 * 3600;   % [s] Earth around the Sun Sidereal Period

g10 = -29404.8E-9;          % [T] Earth's Magnetic Fields components
g11 =  -1450.9E-9;  
h11 =   4652.5E-9;   
H0 = sqrt(g10^2 + g11^2 + h11^2);
A0 = eye(3);                % [] Preallocation of DCM Matrix at t=0s
A0_true = [ 0.36, -0.48,  0.80;
            0.80,  0.60,  0.00;
           -0.48,  0.64,  0.60]; % random initial orientation matrix (different from A0 in dead reckoning)
% 3) Initial Calculations dependant on Input Parameters and Constant
% Parameters
a = R_e + h;              % [m] Semi-Major Axis
Tf = 2*pi*sqrt(a^3/mu_e); % [s] orbit period 
n_e = sqrt(mu_e/a^3);     % [rad/s] Mean Motion of the Satellite Around Earth
n_s = 2*pi/T_s;           % [rad/s] Mean Motion of the sun
P = J_s/c;                % [Pa] Solar Radiation pressure @ 1AU
omega_e = 2*pi/T_e;       % [rad/s] Earth's rotation speed

%% Geometric, Mass, Electrical properties of the Satellite
% 1) Inertia Properties 
Ixx = 22.53E-2;
Iyy = 26.71E-2;
Izz = 33.03E-2;
Ixy = 0; Iyx = Ixy;
Ixz = 0; Izx = Ixz;
Iyz = 0; Izy = Iyz;

%Inertia Matrix - Not Diagonal
I_depl = [Ixx, Ixy, Ixz;
          Iyx, Iyy, Iyz;
          Izx, Izy, Izz];   % [Kg*m^2]

%Inverse of Inertia Matrix - Precomputed 
I_inv = I_depl \ eye(size(I_depl));
r_CM = [0.015; 0.02; 0];    % [m]

% 2) Geometrical properties
L1  = [0; 0; +1];
L2  = [0; +1; 0];
L3  = [0; 0; -1];
L4  = [0; -1; 0];
B1  = [+1; 0; 0];
B2  = [-1; 0; 0];
Panel1  = [+1; 0; 0];
Panel2  = [+1; 0; 0];
Panel3  = [-1; 0; 0];
Panel4  = [-1; 0; 0];
rho_d = 0.1;   
rho_s_body  = 0.5;   
rho_s_panel = 0.1;  
rF1  = [0; 0; +0.113]; % [m]
rF2  = [0; +0.113; 0];
rF3  = [0; 0; -0.113];
rF4  = [0; -0.113; 0];
rF5  = [+0.183; 0; 0];
rF6  = [-0.183; 0; 0];
rF7  = [0; +0.273; 0];
rF8  = [0; -0.273; 0];
rF9  = [0; +0.273; 0];
rF10 = [0; -0.273; 0];
A_body1_4 = 0.082716;
A_body5_6 = 0.051076;
A_panel = 0.0544;

% 3) Electrical Properties 
j_B = [0.01; 0.05; 0.01]; % Residual satellite dipole

%% Gyroscope Parameters
Ts = 0.01;              % [Hz]time step 100Hz

% Tactic gyroscope
bias_deg_hr    = 1.8;                 % [deg/hr]
arw_deg_sqrthr = 0.09;                % [deg/sqrt(hr)]
RRW  = (bias_deg_hr * (pi/180) / 3600) / sqrt(3600); % [rad/s^(3/2)]
ARW = arw_deg_sqrthr * (pi/180) / 60; % [rad/sqrt(s)] Angular Random Walk

Pn_g = ARW^2; % Noise power
Pb_g = RRW^2; % Bias power

Scale_factor = [500; -450; 300]; % Error scale factor in ppm

% In-Run Bias Stability (1.8 deg/h)
Bias_static = [1.8; -1.8; 1.8] * (1/3600) * (pi/180);

% Misalignment errors in radians
g_xy =  0.05 * (pi/180); g_xz = -0.03 * (pi/180);
g_yx = -0.04 * (pi/180); g_yz =  0.06 * (pi/180);
g_zx =  0.02 * (pi/180); g_zy = -0.05 * (pi/180);

M_misalign = [1,  g_xy,  g_xz;
    g_yx,  1,  g_yz;
    g_zx,  g_zy, 1];

%% Star Tracker Parameters (6 fixed stars in FOV, boresight +Y_B)
N_stars = 6;

% Off-boresight angles [rad] around +Y_B (all well inside FoV_half_deg = 12.7 deg)
ang_x = [ 0.5,  6.0, -5.5,  5.0, -6.5,  2.0] * (pi/180);
ang_z = [ 1.0,  5.5,  6.0, -5.0, -4.5, -6.5] * (pi/180);

% Unit vectors in body frame (3 x 6)
B_virt = [tan(ang_x); tan(ang_z); ones(1, N_stars)];
B_virt = B_virt ./ sqrt(sum(B_virt.^2, 1));

% Field of View (retained for the Simulink FOV check block)
FoV_half_deg = 12.7;
cos_FoV = cosd(FoV_half_deg);

% Optics & Noise (Sagitta 10" specification, 2" cross-boresight 1-sigma)
f = 0.05;
sigma_rad = (2 / 3600) * (pi / 180);
var_uv = (f * tan(sigma_rad))^2;

% Noise seeds (1 x 6 channels)
rng(42);
seed_u = randi(1000000, 1, N_stars);
seed_v = randi(1000000, 1, N_stars) + 1;

%% Physical Thresholds for ST_valid (Exclusion Zones + Rate Limit)
omega_max_ST = deg2rad(1.5); % [rad/s] Max angular rate for valid ST lock
cos_sun_excl = cos(40 * (pi/180)); % Cosine of Sun exclusion angle (40 deg)
R_E = 6371e3; % [km] Earth radius
earth_margin = 20 * (pi/180); % [rad] FoV_half_deg + Earth atmosphere margin

% Orbit normal vector (always 90 deg from Earth nadir and Sun at t = 0)
h_orb = [sin(RAAN)*sin(i); -cos(RAAN)*sin(i); cos(i)];

%% A_target (Eclipse: +Y_B on Cassiopeia, +Z_B aligned as close as possible to h_orb)
b = [0.47799905; 0.12671554; 0.86917207];
b = b / norm(b);

x_cass = cross(b, h_orb); x_cass = x_cass / norm(x_cass);
z_cass = cross(x_cass, b);
A_target = [x_cass'; b'; z_cass']; % A_target * b = [0; 1; 0], det = +1

%% Actuators: [X (RW); Y (IW); Z (RW)]
rpm2rad = 2*pi / 60;

% Torque limit and motor lag constant (tau)
T_max_w = [0.008;  0.008;  0.008];  % [Nm] max torque
tau_w = [0.10;   0.10;   0.10];     % [s]  motor time constant

% RPM limits (500 min for IW so it doesn't go through 0)
rpm_min = [-5000;   500;  -5000];   % [rpm]
rpm_max = [ 5000;  5000;   5000];   % [rpm]
rpm_0 = [    0;  2500;      0];     % [rpm] initial speed

I_rw = 0.050 / (5000 * rpm2rad); % [kg*m^2] RW400-50
I_iw = I_rw;                     % [kg*m^2] IW
I_w  = [I_rw; I_iw; I_rw];

% Wheel moments limits
h_min = I_w .* (rpm_min * rpm2rad); % [Nms]
h_max = I_w .* (rpm_max * rpm2rad); % [Nms]
h_r0  = I_w .* (rpm_0   * rpm2rad); % [Nms]

u_test = [-0.012; 0.012; -0.002];   % [Nm] standalone test input

%% Lqr
hr0 = 0.025;
hr0_vec  = [0; 0.025; 0];

hr0_skew = [    0,        -hr0_vec(3),  hr0_vec(2);
             hr0_vec(3),      0,       -hr0_vec(1);
            -hr0_vec(2),  hr0_vec(1),      0];

Aw = I_inv * hr0_skew;

w_det = deg2rad(0.01); % [rad/s]
t_det = 100;           % [s]

% finding poles
sigma = log(norm(omega_0) / w_det) / t_det;
%poles = -sigma * [1.00; 1.01; 1.02];

wn = hr0 / sqrt(Ixx * Izz); %natural freq
%poles = [-sigma + 1i*wn;
%    -sigma - 1i*wn;
%    -sigma];

%% de-tumbling
A_det = Aw;

B_det = I_inv;

%K_det = place(A_det,B_det,poles);
%place() with real and complex poles adds off-diagonal terms based on hr0 
%to cancel the IW gyroscopic coupling, wasting peak torque
K_det = sigma * I_depl;

%% Lqr

A = [Aw, zeros(3);
    eye(3), zeros(3)];

B = [I_inv;
    zeros(3)];

x_alpha_dot = deg2rad(1.5);
x_lqr = deg2rad(1);

u_max_lqr = 0.0004;

Q_lqr = diag([repmat(1/x_alpha_dot^2,1,3),repmat(1/x_lqr^2,1,3)]);
R_lqr = diag(repmat(1/u_max_lqr^2,1,3));
K_lqr = lqr(A,B,Q_lqr,R_lqr);

alpha_sw = deg2rad(5);  % Lyapunov -> LQR

% Math verification
%eig_cl = eig(A_det - B_det * K_det); %needs to be identical to 'poles'
%u0 = -K_det * omega_0;
%fprintf('initial torque u(0): [%.2f, %.2f, %.2f] mNm (max 8.00 mNm)\n', u0*1e3);
%disp('Matrix K_d:'); disp(K_det);

%% Lyapunov
t_ss = 60; % [s] time for reference to reach 99.3% of steady state
tau = 1 / (5 * t_ss);

x_alpha_dot_lyap = deg2rad(3);
x_lyap = 1;

Q_lyap = diag([repmat(1/x_alpha_dot_lyap^2,1,3), repmat(1/x_lyap^2,1,3)]);

u_max_lyap = 0.0010; % [Nm]

R_lyap = diag(repmat(1/u_max_lyap^2,1,3));
K_lyap = lqr(A, B, Q_lyap, R_lyap);

k1 = mean(diag(K_lyap(:,1:3)));
k2 = mean(diag(K_lyap(:,4:6)));

%% A_target_sun (Sunlight: +X_B on Sun, +Z_B aligned with h_orb)
t_mid = 0;
s = [cos(n_s * t_mid); sin(n_s * t_mid) * cos(epsilon); sin(n_s * t_mid) * sin(epsilon)];
s = s / norm(s);

y_sun = cross(h_orb, s); y_sun = y_sun / norm(y_sun);
z_sun = cross(s, y_sun);
A_target_sun = [s'; y_sun'; z_sun']; % A_target_sun * s = [1; 0; 0], det = +1

%% Task 5: Run simulation
% Run Simulation
out = sim('cubesat', 'Solver', 'ode4', 'FixedStep', '1e-2', 'StopTime', 'Tf');

% Data extraction
t        = out.t;
M_srp    = out.M_srp;
M_mag    = out.M_mag;
M_gg     = out.M_gg;
r_N      = out.r_N; 
u_cmd    = squeeze(out.u).';
M_c      = squeeze(out.M_c).';
w_whl    = squeeze(out.sat).';
w_b      = squeeze(out.omega_body).';
sat      = out.sat;
ctrl_trq = out.u;

omega_body = squeeze(out.omega_body);
omega_norm = vecnorm(omega_body)';

A_real = out.A_real; 
A_est  = out.A_est;   

% Base loop length STRICTLY on the physical dimension of the estimated matrix
N_samples = size(A_est, 3);

% Sanity check: prevent comparing continuous A_real with discrete A_est
if size(A_real, 3) ~= N_samples
    error('Critical mismatch: A_real has %d samples, and A_est has %d. Set "Sample time = 0.1" in both "To Workspace" blocks in Simulink.', size(A_real, 3), N_samples);
end

% Generate uniform time axis matching the number of elements
t_tilde = linspace(0, out.tout(end), N_samples)';

% Preallocate
error_pitch = zeros(N_samples, 1);
error_yaw   = zeros(N_samples, 1);
error_roll  = zeros(N_samples, 1);

% Calculate errors
for k = 1:N_samples
    A_r = A_real(:,:,k);
    A_e = A_est(:,:,k);

    % Error matrix
    A_err = A_e * A_r'; 

    % Extract angles
    error_roll(k)  = -A_err(2,3); 
    error_pitch(k) =  A_err(1,3); 
    error_yaw(k)   = -A_err(1,2); 
end

% Convert to arcsec
arcsec_conv = (180/pi) * 3600;
error_roll_arcsec  = error_roll  * arcsec_conv;
error_pitch_arcsec = error_pitch * arcsec_conv;
error_yaw_arcsec   = error_yaw   * arcsec_conv;

%% Plots

% Plot Attitude Errors (Star Tracker)
figure('Name', 'Attitude Errors [arcsec]');

subplot(3,1,1);
plot(t_tilde, error_roll_arcsec, 'b', 'LineWidth', 1);
grid on; ylabel('Pitch ["]'); 
title('Cross-Boresight 1');

subplot(3,1,2);
plot(t_tilde, error_pitch_arcsec, 'r', 'LineWidth', 1);
grid on; ylabel('Roll ["]'); 
title('Boresight Error');

subplot(3,1,3);
plot(t_tilde, error_yaw_arcsec, 'k', 'LineWidth', 1);
grid on; ylabel('Yaw ["]'); xlabel('Time [s]');
title('Cross-Boresight 2');

% Plot 1: Perturbation comparisons (logarithmic scale)
figure('Name', 'Disturbances comparison', 'Color', 'w');
semilogy(t, vecnorm(M_mag, 2, 2), 'r', 'LineWidth', 1.5); hold on;
semilogy(t, vecnorm(M_gg,  2, 2), 'b', 'LineWidth', 1.5);
semilogy(t, vecnorm(M_srp, 2, 2), 'g', 'LineWidth', 1.5);
grid on; xlabel('Time [s]'); ylabel('Torque Magnitude [Nm]');
legend('M_{mag}', 'M_{GG}', 'M_{SRP}', 'Location', 'best');
title('Perturbation torques magnitude');

% Plot 2: Earth 3D orbit + Trajectory plot
ecl_i = find(out.its_eclipse_time, 1, 'first');
ecl_f = find(out.its_eclipse_time, 1, 'last');
figure('Name', '3D Orbit', 'Color', 'w');
[X, Y, Z] = sphere(40);
surf(X*R_e, Y*R_e, Z*R_e, 'FaceColor', [0.2 0.5 0.8], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
hold on; plot3(r_N(:,1), r_N(:,2), r_N(:,3), 'k', 'LineWidth', 2);
axis equal; grid on; view(45, 30);
xlabel('X_N'); ylabel('Y_N'); zlabel('Z_N');
plot3(r_N(ecl_i:ecl_f, 1), r_N(ecl_i:ecl_f, 2), r_N(ecl_i:ecl_f, 3), 'r', 'LineWidth', 2)
title('Satellite Orbit 3D');

% plot3(r_N(:,1), r_N(:,2), r_N(:,3), 'k', 'LineWidth', 2);
%Start point (t=0)
plot3(r_N(1,1), r_N(1,2), r_N(1,3), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 10);
dir_vector = r_N(2,:) - r_N(1,:); %velocity vector at t0
dir_vector = (dir_vector / norm(dir_vector)) * R_e * 0.5;
quiver3(r_N(1,1), r_N(1,2), r_N(1,3),dir_vector(1), dir_vector(2), dir_vector(3),'Color', 'r', 'LineWidth', 2.5, 'MaxHeadSize', 0.5);
S_N_out = out.S_N_out; %Sun vector at t=0
S_vec = S_N_out(1, :); 
S_vec = S_vec / norm(S_vec);
L = R_e * 2;
quiver3(0, 0, 0, S_vec(1)*L, S_vec(2)*L, S_vec(3)*L,'Color', 'y', 'LineWidth', 2);
text(S_vec(1)*L*1.1, S_vec(2)*L*1.1, S_vec(3)*L*1.1, 'SUN', 'Color', 'y');

%Trajectory plot
plot3(r_N(:,1), r_N(:,2), r_N(:,3), 'k', 'LineWidth', 2);
%Start point (t=0)
plot3(r_N(1,1), r_N(1,2), r_N(1,3), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 10);

% Velocity direction arrow
dir_vector = r_N(2,:) - r_N(1,:); %velocity vector at t0
dir_vector = (dir_vector / norm(dir_vector)) * R_e * 0.5;
quiver3(r_N(1,1), r_N(1,2), r_N(1,3), ...
    dir_vector(1), dir_vector(2), dir_vector(3), ...
    'Color', 'r', 'LineWidth', 2.5, 'MaxHeadSize', 0.5);

% 1) Ideal (controller u) vs Real (wheel M_c) torque
labels = {'X', 'Y', 'Z'};
figure('Name', 'Torque: Ideal vs Real', 'Color', 'w');
for k = 1:3
    subplot(3,1,k);
    plot(t, u_cmd(:,k)*1e3, 'Color', [0.7 0.7 0.7], 'LineWidth', 1); hold on;
    plot(t, M_c(:,k)*1e3,   'b', 'LineWidth', 1.2);
    grid on; ylabel([labels{k} ' [mNm]']);
    if k == 1
        title('Ideal Command (u) vs Actual Wheel Torque (M_c)');
        legend('Ideal u', 'Actual M_c', 'Location', 'best');
    end
end
xlabel('Time [s]');

% 2) Wheel speeds [rpm] with RW & IW limits
figure('Name', 'Wheel Speeds', 'Color', 'w');
plot(t, w_whl / rpm2rad, 'LineWidth', 1.2); hold on;
yline( 5000, 'k--');
yline(-5000, 'k--');
yline(  500, 'r:', 'IW min');
grid on; xlabel('Time [s]'); ylabel('Speed [rpm]');
title('Reaction & Momentum Wheel Speeds');
legend('X (RW)', 'Y (IW)', 'Z (RW)', 'RW/IW Max', 'Location', 'best');

% 3) Spacecraft angular velocity
figure('Name', 'Angular Velocity', 'Color', 'w');
plot(t, w_b(:,1), 'r', t, w_b(:,2), 'g', t, w_b(:,3), 'b', ...
    t, vecnorm(w_b, 2, 2), 'm--', 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('\omega [rad/s]');
title('Spacecraft Angular Velocity');
legend('\omega_x', '\omega_y', '\omega_z', '||\omega||', 'Location', 'best');

%% True Pointing Error wrt A_target
A_r = out.A_real;
N_s = size(A_r, 3);
t_a = linspace(0, out.tout(end), N_s)';

theta_err = zeros(N_s, 1);
for k = 1:N_s
    c_val = (trace(A_r(:,:,k) * A_target') - 1) / 2;
    theta_err(k) = acosd(max(-1, min(1, c_val)));
end

figure('Name', 'True Pointing Error', 'Color', 'w');
plot(t_a, theta_err, 'b', 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('\theta_e [deg]');
title('True Pointing Error wrt A_{target}');

err_T  = acosd(max(-1, min(1, (trace(A_r(:,:,end) * A_target') - 1) / 2)));
err_Tr = acosd(max(-1, min(1, (trace(A_r(:,:,end) * A_target ) - 1) / 2)));

%% True Pointing Error wrt Active Target (Sun / Cassiopeia)
A_r = out.A_real;
N_s = size(A_r, 3);
t_a = linspace(0, out.tout(end), N_s)';
ecl_at_a = interp1(t, double(out.its_eclipse_time), t_a, 'nearest') > 0.5;

theta_err = zeros(N_s, 1);
for k = 1:N_s
    if ecl_at_a(k)
        A_ref = A_target;
    else
        A_ref = A_target_sun;
    end
    c_val = (trace(A_r(:,:,k) * A_ref') - 1) / 2;
    theta_err(k) = acosd(max(-1, min(1, c_val)));
end

figure('Name', 'True Pointing Error', 'Color', 'w');
plot(t_a, theta_err, 'b', 'LineWidth', 1.2); hold on;
if ~isempty(ecl_i)
    xline(t(ecl_i), 'r--', 'Eclipse start');
    xline(t(ecl_f), 'g--', 'Eclipse end');
end
grid on; xlabel('Time [s]'); ylabel('\theta_e [deg]');
title('True Pointing Error wrt Active Target (Sun / Cassiopeia)');
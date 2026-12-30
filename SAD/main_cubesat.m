clear; clc; close all;
% Group 39 - SAD Main Script Matlab - Revised 21/12/2026 %

%% 1) Orbit parameters and environment
%  1.0) Input Parameters: Keplerian elements 
h = 1629E3;             % [m]   Altitude
e = 0.01;               % []    Eccentricity
i = deg2rad(45);        % [rad] Inclination
RAAN = deg2rad(0);      % [rad] Right Ascension of ascending node
AOP = deg2rad(0);       % [rad] Argument of Periapsis
theta_0 = deg2rad(0);   % [rad] True anomaly at t=0s

%  1.1) Launcher Input parameters
omega_0 = [0.03; 0.07; 0.05];   % [rad/s] Initial Angular Rates

%  1.2) Constant Parameters: 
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

g10 = -29404.8E-9;          % [T] Earth's Magnetic Fields components, 
g11 =  -1450.9E-9;  
h11 =   4652.5E-9;   
H0 = sqrt(g10^2 + g11^2 + h11^2);
A0 = eye(3);                % [] Preallocation of DCM Matrix at t=0s
A0_true = [ 0.36, -0.48,  0.80;
            0.80,  0.60,  0.00;
           -0.48,  0.64,  0.60]; % random initial orientation matrix (different from A0 in dead reckoning)

% 3) Initial Calculations dependant on Input Parameters and Constants
a = R_e + h;               % [m] Semi-Major Axis
Tf = 2*pi*sqrt(a^3/mu_e);  % [s] orbit period 
n_e = sqrt(mu_e/a^3);      % [rad/s] Mean Motion of the Satellite Around Earth
n_s = 2*pi/T_s;            % [rad/s] Mean Motion of the sun
P = J_s/c;                 % [Pa] Solar Radiation pressure @ 1AU
omega_e = 2*pi/T_e;        % [rad/s] Earth's rotation speed

%% Geometric, Mass, Electrical properties of the Satellite
% 1) Inertia Properties 
Ixx = 22.53E-2;
Iyy = 26.71E-2;
Izz = 33.03E-2;
I_diag = [Ixx, Iyy, Izz];

%Inertia Matrix - Not Diagonal
I_depl = diag(I_diag);  % [Kg*m^2]

%Inverse of Inertia Matrix - Precomputed - faster execution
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

%% Gyroscope Parameters (ADIS16490) ================ UNITS - DATASHEET NAME - INFO ==================================================================
rng(42);                                        % 0) [] fixed draw of deterministic errors
sk = @(v)[0 -v(3) v(2); v(3) 0 -v(1); -v(2) v(1) 0]; % Skew Symmetric Matrix Definition
gyro_sat = deg2rad(100);                        % 1) [rad/s] - "Dynamic Range" - Saturation limit for each axis
gyro_resolution = deg2rad(7.6294E-8);           % 2) [rad/s/LSB] - "Sensitivity" - Least Significant Bit, analog to digital conversion 32bit ADC
gyro_sf = diag(1 + 1.7E-3*randn(3,1));          % 3) [-] - "Sensitivity repeatability" - Scale Factor deviation from calibrated value
gyro_mis_axax = deg2rad(0.05/3)*randn(3);       % 4) [rad] - "Misalignment Axis to axis" - Non orthogonality between axis
gyro_mis_axax(1:4:end) = 0;
gyro_mis_axpack = deg2rad(0.25/3)*randn(3,1);   % 5) [rad] - "Misalignment Axis to frame (package)" - True Misalignment as rotation angle
gyro_non_linearity = 0.3;                       % 6) [%] - "Best fit straight line, full scale (FS)" - Omitted because from datasheet is 10-5 °/s 
gyro_bias_static = (8.7266E-6)*randn(3,1);      % 7) [rad/s] - "Bias Repeatability" - turn-on bias: constant offset, different each power cycle 1.8°/hr 
ARW = 0.09*pi/180 /60;                          % 8) [rad/sqrt(s)] - "Angle Random Walk" - Angle Random Walk
RRW = 1.7*pi/180/3600/60;                       % 9) [rad/s^3/2] - "Allan Variance fig7" - White noise driving the bias's derivative
gyro_sampletime = 0.02;                         % 10) [s] Sample time of the sensors - 50Hz

Pn_g = ARW^2;                                   % Noise power -> ARW squared
Pb_g = RRW^2;                                   % Bias power -> RRW squared

R_pkg = eye(3) - sk(gyro_mis_axpack);           % small-angle rotation, 1 matrix minus skew gyro misalignment axis - package
A_eps = (eye(3) + gyro_mis_axax)*R_pkg;         % A_eps = (I+N)(I-[eps x]), 1 matrix plus gyro non orthogonality axis - axis
gyro_GA = gyro_sf * A_eps;                      % G * A_eps -> Gain block (Matrix K*u)
% ===================================================================================================================================================

%% Star Tracker Parameters (6 fixed stars in FOV, boresight +Z_B) ================ UNITS - DATASHEET NAME - INFO ==================================================================
N_stars = 6;
star_t_sampletime = 0.1;
% Off-boresight angles [rad] around +Y_B (all well inside FoV_half_deg = 12.7 deg)
ang_x = [ 1.0,  8.5, -8.0,  8.0, -8.5, -1.5] * (pi/180);
ang_z = [ 9.5,  7.5,  8.0, -7.5, -7.0, -10.0] * (pi/180);

% Unit vectors in body frame (3 x 6)
B_virt = [tan(ang_x); tan(ang_z); ones(1, N_stars)];
B_virt = B_virt ./ sqrt(sum(B_virt.^2, 1));

% Field of View (retained for the Simulink FOV check block)
FoV_half_deg = 12.7;
cos_FoV = cosd(FoV_half_deg);

% Optics & Noise (Sagitta 10" specification, 2" cross-boresight 1-sigma)
f = 0.05;
sigma_rad = (2 * sqrt(N_stars) / 3600) * (pi / 180);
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
% ===================================================================================================================================================

%% A_target (Eclipse: +Y_B on Cassiopeia, +Z_B aligned as close as possible to h_orb)
b = [0.47799905; 0.12671554; 0.86917207];
b = b / norm(b);

x_cass = cross(b, h_orb); x_cass = x_cass / norm(x_cass);
z_cass = cross(x_cass, b);
A_target = [x_cass'; b'; z_cass']; % A_target * b = [0; 1; 0], det = +1

%% Actuators: [X (RW); Y (IW); Z (RW)] - RW400-50 AAC CLYDE SPACE ================ UNITS - DATASHEET NAME - INFO ==================================================================
rpm2rad = 2*pi/60;                         % 1) [] Conversion factor from revolution per minute to SI units
T_max_acc = [0.008; 0.008; 0.008];         % 5) [Nm] Torque limit (max torque generated by the wheels), accelerating
T_max_dec = [0.012; 0.012; 0.012];         % 6) [Nm] Torque limit (max torque generated by the wheels), decelerating
tau_w   = [0.10; 0.10; 0.10];              % 7) [s] Motor lag time constant (modelled as a LPF, 1st order)
rpm_min = [-5000; 500; -5000];             % 8) [rpm] Minimum rotations per minute, w is signed so negative with max abs value for the RW, nonzero for the IW
rpm_max = [ 5000; 5000; 5000];             % 9) [rpm] Maximum rotations per minute, same w for each one of them
rpm_0   = [0; 2500; 0];                    % 10) [rpm] Initial speed, zero for RW, nonzero for IW
I_rw = 50E-3 / (5000*rpm2rad);             % 11) [kg*m^2] Inertia of the reaction wheels - RW400-50 - h = Iw -> I = h/w (From Total momentum storage)
I_iw = I_rw;                               % 12) [kg*m^2] Inertia of the inertia wheel - RW400-50 
I_w = [I_rw; I_iw; I_rw];                  % Allocation of the inertia in the correct positions RW - IW - RW
h_min = I_w .* (rpm_min * rpm2rad);        % [-0.05; 0.005; -0.05] Nms
h_max = I_w .* (rpm_max * rpm2rad);        % [ 0.05; 0.050;  0.05] Nms
h_r0  = I_w .* (rpm_0   * rpm2rad);        % [ 0;    0.025;  0   ] Nms

%% Lqr
hr0 = 0.025;
hr0_vec  = [0; 0.025; 0];

hr0_skew = [ 0, -hr0_vec(3),  hr0_vec(2);
             hr0_vec(3),  0, -hr0_vec(1);
            -hr0_vec(2),  hr0_vec(1), 0];

Aw = I_inv * hr0_skew;

w_det  = deg2rad(0.01); % [rad/s]
t_det = 100; % [s]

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

alpha_sw = deg2rad(5);  %Lyapunov -> LQR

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

K_lyap = lqr(A,B,Q_lyap,R_lyap);

k1 = mean(diag(K_lyap(:,1:3)));
k2 = mean(diag(K_lyap(:,4:6)));

%% A_target_sun (Sunlight: +X_B on Sun, +Z_B aligned with h_orb)
t_mid = 0;
s = [cos(n_s * t_mid); sin(n_s * t_mid) * cos(epsilon); sin(n_s * t_mid) * sin(epsilon)];
s = s / norm(s);

y_sun = cross(h_orb, s); y_sun = y_sun / norm(y_sun);
z_sun = cross(s, y_sun);
A_target_sun = [s'; y_sun'; z_sun']; % A_target_sun * s = [1; 0; 0], det = +1

%% Run simulation and plots
enableControl = 1; % 0 = Uncontrolled, 1 = Controlled

% Run Simulation
out = sim('cubesat', 'Solver', 'ode4', 'FixedStep', '5e-3', 'StopTime', 'Tf');

% Data extraction
t = out.t;
M_srp = out.M_srp;
M_mag = out.M_mag;
M_gg = out.M_gg;
r_N = out.r_N;
u_cmd = squeeze(out.u).';
M_c = squeeze(out.M_c).';
w_whl = squeeze(out.omega_wheels).';
w_b = squeeze(out.omega_body).';
omega_wheels = out.omega_wheels;
ctrl_trq = out.u;

omega_body = squeeze(out.omega_body);
omega_norm = vecnorm(omega_body)';

theta_err = squeeze(out.theta_err);
theta_err = theta_err(:);
t_theta = linspace(0, out.tout(end), numel(theta_err))';

ecl_i = find(out.its_eclipse_time, 1, 'first');
ecl_f = find(out.its_eclipse_time, 1, 'last');

A_real = out.A_BN;
A_est  = out.A_est;

% Uncontrolled / Controlled Main Plot
if enableControl == 1
    mode_str = 'Controlled';
    col = 'b';
else
    mode_str = 'Uncontrolled';
    col = 'r';
end

figure('Name', [mode_str ' - Rate & Pointing Error'], 'Color', 'w');

subplot(2,1,1);
plot(t, rad2deg(omega_norm), col, 'LineWidth', 1.2); hold on;
yline(1.5, 'k:', 'ST limit (1.5 deg/s)');
grid on; ylabel('||\omega_B|| [deg/s]');
ylim([0 6.5]); xlim([0 t(end)]);
title([mode_str ' Dynamics over One Orbit']);

subplot(2,1,2);
plot(t_theta, theta_err, col, 'LineWidth', 1.2); hold on;
if ~isempty(ecl_i)
    xline(t(ecl_i), 'k--', 'Eclipse start', 'LabelVerticalAlignment', 'bottom');
    xline(t(ecl_f), 'k--', 'Eclipse end', 'LabelVerticalAlignment', 'bottom');
end
grid on; xlabel('Time [s]'); ylabel('\theta_e [deg]');
ylim([0 185]); xlim([0 t(end)]);

% Spacecraft angular velocity
figure('Name', [mode_str ' - Angular Velocity'], 'Color', 'w');
plot(t, w_b(:,1), 'r', t, w_b(:,2), 'g', t, w_b(:,3), 'b', ...
    t, omega_norm, 'm--', 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('\omega [rad/s]'); xlim([0 t(end)]);
title([mode_str ' Spacecraft Angular Velocity']);
legend('\omega_x', '\omega_y', '\omega_z', '||\omega||', 'Location', 'best');

if enableControl == 0
    fprintf('UNCONTROLLED | ||w||: min=%.2f, mean=%.2f, max=%.2f deg/s | theta_e: mean=%.1f, max=%.1f deg\n', ...
        min(rad2deg(omega_norm)), mean(rad2deg(omega_norm)), max(rad2deg(omega_norm)), ...
        mean(theta_err), max(theta_err));
    return;
end

fprintf('CONTROLLED   | ST lock (<1.5 deg/s): %.1f s | Detumbled (<0.01 deg/s): %.1f s\n', ...
    t(find(rad2deg(omega_norm) < 1.5, 1, 'first')), ...
    t(find(rad2deg(omega_norm) < 0.01, 1, 'first')));

%% Controlled-Only Processing & Plots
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

mask_st = t_tilde > 50;

figure('Name', 'Star Tracker Errors [arcsec] (ST Active)', 'Color', 'w');
subplot(3,1,1); plot(t_tilde(mask_st), error_roll_arcsec(mask_st),  'b'); grid on; ylim([-25 25]); ylabel('Roll X ["]');  title('Cross-Boresight 1');
subplot(3,1,2); plot(t_tilde(mask_st), error_pitch_arcsec(mask_st), 'k'); grid on; ylim([-25 25]); ylabel('Pitch Y ["]'); title('Cross-Boresight 2');
subplot(3,1,3); plot(t_tilde(mask_st), error_yaw_arcsec(mask_st),   'r'); grid on; ylim([-60 60]); ylabel('Yaw Z ["]');   title('Boresight Error (+Z_B)'); xlabel('Time [s]');

% Plot 1: Perturbation comparisons (logarithmic scale)
figure('Name', 'Disturbances comparison', 'Color', 'w');
semilogy(t, vecnorm(M_mag, 2, 2), 'r', 'LineWidth', 1.5); hold on;
semilogy(t, vecnorm(M_gg,  2, 2), 'b', 'LineWidth', 1.5);
semilogy(t, vecnorm(M_srp, 2, 2), 'g', 'LineWidth', 1.5);
grid on; xlabel('Time [s]'); ylabel('Torque Magnitude [Nm]');
legend('M_{mag}', 'M_{GG}', 'M_{SRP}', 'Location', 'best');
title('Perturbation torques magnitude');
xlim([0 t(end)]);
ylim([1e-9 1e-5]);

% Plot 2: Earth 3D orbit + Trajectory plot
figure('Name', '3D Orbit', 'Color', 'w');
[X, Y, Z] = sphere(40);
surf(X*R_e, Y*R_e, Z*R_e, 'FaceColor', [0.2 0.5 0.8], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
hold on; plot3(r_N(:,1), r_N(:,2), r_N(:,3), 'k', 'LineWidth', 2);
axis equal; grid on; view(45, 30);
xlabel('X_N'); ylabel('Y_N'); zlabel('Z_N');
plot3(r_N(ecl_i:ecl_f, 1), r_N(ecl_i:ecl_f, 2), r_N(ecl_i:ecl_f, 3), 'r', 'LineWidth', 2);
title('Satellite Orbit 3D');

plot3(r_N(1,1), r_N(1,2), r_N(1,3), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 10);
dir_vector = r_N(2,:) - r_N(1,:);
dir_vector = (dir_vector / norm(dir_vector)) * R_e * 0.5;
quiver3(r_N(1,1), r_N(1,2), r_N(1,3), dir_vector(1), dir_vector(2), dir_vector(3), 'Color', 'r', 'LineWidth', 2.5, 'MaxHeadSize', 0.5);
S_N_out = out.S_N_out;
S_vec = S_N_out(1, :) / norm(S_N_out(1, :));
L = R_e * 2;
quiver3(0, 0, 0, S_vec(1)*L, S_vec(2)*L, S_vec(3)*L, 'Color', 'y', 'LineWidth', 2);
text(S_vec(1)*L*1.1, S_vec(2)*L*1.1, S_vec(3)*L*1.1, 'SUN', 'Color', 'y');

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

%% Attitude Determination Error (A_est vs true A_BN)
ecl_at_a = interp1(t, double(out.its_eclipse_time), t_tilde, 'nearest') > 0.5;

ang = @(E) atan2d(0.5*norm([E(2,3)-E(3,2); E(3,1)-E(1,3); E(1,2)-E(2,1)]), ...
    (trace(E) - 1)/2);

theta_est    = zeros(N_samples, 1);
theta_pt_est = zeros(N_samples, 1);
for k = 1:N_samples
    if ecl_at_a(k)
        A_ref = A_target;
    else
        A_ref = A_target_sun;
    end
    A_k = A_est(:,:,k);
    theta_est(k)    = ang(A_k * A_real(:,:,k)');
    theta_pt_est(k) = ang(A_k * A_ref');
end

figure('Name', 'Attitude Determination Error', 'Color', 'w');

subplot(2,1,1);
semilogy(t_tilde, theta_est, 'b', 'LineWidth', 1.2); hold on;
if ~isempty(ecl_i)
    xline(t(ecl_i), 'r--', 'Eclipse start');
    xline(t(ecl_f), 'g--', 'Eclipse end');
end
grid on; xlabel('Time [s]'); ylabel('\theta_{est} [deg]');
title('Attitude Determination Error (A_{est} vs A_{BN})');

subplot(2,1,2);
plot(t_theta, theta_err, 'b', 'LineWidth', 1.2); hold on;
plot(t_tilde, theta_pt_est, 'r--', 'LineWidth', 1);
grid on; xlabel('Time [s]'); ylabel('\theta_e [deg]');
legend('True', 'Estimated');
title('Pointing Error wrt Active Target');

%% Pointing Error with Steady-State Inset
c_true = [0.00 0.30 0.72];
c_est  = [0.85 0.16 0.16];

fig = figure('Name', 'Pointing Error (Inset)', 'Color', 'w');

ax1 = axes('Position', [0.08 0.14 0.89 0.78]); hold(ax1, 'on');
plot(ax1, t_theta, theta_err,    '-',  'Color', c_true, 'LineWidth', 1.7, 'DisplayName', 'True');
plot(ax1, t_tilde, theta_pt_est, '--', 'Color', c_est,  'LineWidth', 1.1, 'DisplayName', 'Estimated');

if ~isempty(ecl_i)
    xline(ax1, t(ecl_i), '--', 'Eclipse start', 'Color', [0.55 0.55 0.55], ...
        'LabelOrientation', 'aligned', 'LabelHorizontalAlignment', 'right', ...
        'DisplayName', 'Eclipse');
    xline(ax1, t(ecl_f), '--', 'Eclipse end',   'Color', [0.55 0.55 0.55], ...
        'LabelOrientation', 'aligned', 'LabelHorizontalAlignment', 'left', ...
        'HandleVisibility', 'off');
end

xlim(ax1, [0 t(end)]); ylim(ax1, [0 115]);
xlabel(ax1, 'Time [s]'); ylabel(ax1, 'Pointing Error [deg]');
title(ax1, 'Pointing Error wrt Active Target');
grid(ax1, 'on'); box(ax1, 'off'); set(ax1, 'FontSize', 11);
legend(ax1, 'Orientation', 'horizontal', 'Location', 'northeast');

% Steady-state eclipse zoom window (Cassiopeia pointing)
x_z = [3500, 3700];
plot(ax1, x_z, [0 0], 'k', 'LineWidth', 2.4, 'HandleVisibility', 'off');

% Plot Estimated first so sensor noise does not occlude the True curve
ax2 = axes('Position', [0.44 0.45 0.195 0.37]); hold(ax2, 'on');
plot(ax2, t_tilde, theta_pt_est, '-', 'Color', c_est,  'LineWidth', 0.45);
plot(ax2, t_theta, theta_err,    '-', 'Color', c_true, 'LineWidth', 1.5);
xlim(ax2, x_z);
m1 = t_theta >= x_z(1) & t_theta <= x_z(2);
m2 = t_tilde >= x_z(1) & t_tilde <= x_z(2);
ylim(ax2, [0, max([theta_err(m1); theta_pt_est(m2)]) * 1.15]);
grid(ax2, 'on'); box(ax2, 'on'); set(ax2, 'FontSize', 9);

% Map zoom bounds to normalized figure coordinates for connector lines
p1 = ax1.Position; p2 = ax2.Position;
xf = p1(1) + (x_z - ax1.XLim(1)) / diff(ax1.XLim) * p1(3);
yf = p1(2) + (0   - ax1.YLim(1)) / diff(ax1.YLim) * p1(4);
annotation(fig, 'line', [xf(1), p2(1)], [yf, p2(2)], 'Color', 'k', 'LineWidth', 1);
annotation(fig, 'line', [xf(2), p2(1)+p2(3)], [yf, p2(2)], 'Color', 'k', 'LineWidth', 1);

%% Summary metrics for Chapter 3 tables
m_sun = (t_theta > 300 & t_theta < t(ecl_i)-10) | (t_theta > t(ecl_f)+250);
m_ecl = (t_theta > t(ecl_i)+250 & t_theta < t(ecl_f)-10);

% Slew settling times (< 0.1 deg after each transition)
t_slew_init = t_theta(find(t_theta > 100 & theta_err < 0.1, 1, 'first'));
t_slew_in   = t_theta(find(t_theta > t(ecl_i)+5 & theta_err < 0.1, 1, 'first')) - t(ecl_i);
t_slew_out  = t_theta(find(t_theta > t(ecl_f)+5 & theta_err < 0.1, 1, 'first')) - t(ecl_f);

fprintf('\n=== CHAPTER 3 METRICS ===\n');
fprintf('Eclipse window: [%.1f, %.1f] s (duration %.1f s)\n', t(ecl_i), t(ecl_f), t(ecl_f)-t(ecl_i));
fprintf('Disturbances max [Nm]: M_mag=%.2e | M_GG=%.2e | M_SRP=%.2e\n', ...
    max(vecnorm(M_mag,2,2)), max(vecnorm(M_gg,2,2)), max(vecnorm(M_srp,2,2)));
fprintf('Slews (<0.1 deg): init=%.1f s | ecl_in=%.1f s | ecl_out=%.1f s\n', ...
    t_slew_init, t_slew_in, t_slew_out);
fprintf('Sun SS pointing [deg]: mean=%.4f | std=%.4f | max=%.4f\n', ...
    mean(theta_err(m_sun)), std(theta_err(m_sun)), max(theta_err(m_sun)));
fprintf('Eclipse SS pointing [deg]: mean=%.4f | std=%.4f | max=%.4f\n', ...
    mean(theta_err(m_ecl)), std(theta_err(m_ecl)), max(theta_err(m_ecl)));
fprintf('ST 1-sigma [arcsec]: roll=%.2f | pitch=%.2f | yaw=%.2f\n', ...
    std(error_roll_arcsec(mask_st)), std(error_pitch_arcsec(mask_st)), std(error_yaw_arcsec(mask_st)));
fprintf('Actuators: max |M_c|=%.2f mNm | RW_X [%.0f, %.0f] rpm | IW_Y [%.0f, %.0f] rpm | RW_Z [%.0f, %.0f] rpm\n', ...
    max(abs(M_c(:)))*1e3, ...
    min(w_whl(:,1)/rpm2rad), max(w_whl(:,1)/rpm2rad), ...
    min(w_whl(:,2)/rpm2rad), max(w_whl(:,2)/rpm2rad), ...
    min(w_whl(:,3)/rpm2rad), max(w_whl(:,3)/rpm2rad));
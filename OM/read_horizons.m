function [t_sec, jd, kep_eph, r_eph, v_eph, dates] = read_horizons(filename, mu_E)
% Extraction of osculating orbital elements and Cartesian states from JPL Horizons ephemerides
%
% PROTOTYPE:
% [t_sec, jd, kep_eph, r_eph, v_eph, dates] = read_horizons(filename, mu_E)
%
% INPUT:
% filename [1xN]  path to JPL Horizons CSV file      [-]
% mu_E     [1x1]  Earth gravitational parameter      [km^3/s^2]
%
% OUTPUT:
% t_sec    [Nx1]  elapsed time from initial epoch    [s]
% jd       [Nx1]  Julian date (TDB)                  [days]
% kep_eph  [Nx6]  osculating Keplerian elements      [km, -, rad, rad, rad, rad]
% r_eph    [Nx3]  position vectors                   [km]
% v_eph    [Nx3]  velocity vectors                   [km/s]
% dates    [Nx1]  calendar epochs (TDB, string)      [-]
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 21-12-26: current version

% Read file and locate start/end of ephemeris block
lines = readlines(filename);

soe_idx = find(startsWith(strtrim(lines), '$$SOE'), 1, 'first');
eoe_idx = find(startsWith(strtrim(lines), '$$EOE'), 1, 'first');

if isempty(soe_idx) || isempty(eoe_idx)
    error('Could not find $$SOE or $$EOE markers in %s.', filename);
end

% Remove blank lines and preallocate output arrays
data_lines = lines(soe_idx + 1 : eoe_idx - 1);
data_lines = data_lines(strlength(strtrim(data_lines)) > 0);
N = length(data_lines);

jd      = zeros(N, 1);
dates   = strings(N, 1);
kep_eph = zeros(N, 6);
r_eph   = zeros(N, 3);
v_eph   = zeros(N, 3);

% Parse ephemeris rows and convert Keplerian elements to Cartesian state
for k = 1:N
    tokens = split(data_lines(k), ',');

    jd(k)    = str2double(tokens(1));
    dates(k) = strtrim(tokens(2));

    a     = str2double(tokens(12));              % semi-major axis     [km]
    e     = str2double(tokens(3));               % eccentricity        [-]
    inc   = deg2rad(str2double(tokens(5)));      % inclination         [rad]
    RAAN  = deg2rad(str2double(tokens(6)));      % RAAN                [rad]
    omega = deg2rad(str2double(tokens(7)));      % pericenter anomaly  [rad]
    th    = deg2rad(str2double(tokens(11)));     % true anomaly        [rad]

    kep_eph(k, :) = [a, e, inc, RAAN, omega, th];

    [r_k, v_k] = kep2car(a, e, inc, RAAN, omega, th, mu_E);
    r_eph(k, :) = r_k';
    v_eph(k, :) = v_k';
end

% Elapsed time relative to initial epoch
t_sec = (jd - jd(1)) * 86400;
end
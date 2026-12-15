function dkep = ode_gauss(~, kep, mu_E, J2, Re, drag)

% compute the time derivatives of Keplerian elements using Gauss's equations (TNH frame)
%
% PROTOTYPE:
%  dkep = ode_gauss(t, kep, mu_E, J2, Re, drag)
%
% INPUT:
% t                 [1x1]   time (unused)                               [s]
% kep               [6x1]   Keplerian elements [a; e; i; OM; om; th]    [km, -, rad, rad, rad, rad]
% mu_E              [1x1]   Earth's gravity constant                    [km^3/s^2]
% J2                [1x1]   J2 perturbation                             [-]
% Re                [1x1]   Earth's radius                              [km]
% drag              [struct]atmospheric drag parameters                 [-]
%
% OUTPUT:
% dkep              [6x1]   Keplerian elements time derivatives         [km/s, 1/s, rad/s, rad/s, rad/s, rad/s]
%
% FUNCTIONS CALLED:
%  kep2car, acc_J2, atm_drag
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 14-12-26: first version

% Unpack Keplerian elements and convert to Cartesian state
a = kep(1); e = kep(2); i = kep(3);
OM = kep(4); om = kep(5); th = kep(6);
[rr, vv] = kep2car(a, e, i, OM, om, th, mu_E);

% Perturbing accelerations in ECI
aJ2 = acc_J2(rr, mu_E, J2, Re);
a_drag = atm_drag(rr, vv, Re, drag.omega, drag.cD, drag.A_M);
a_p_car = aJ2 + a_drag;

% TNH unit vectors and projection
% Tangential unit vector (aligned with velocity)
t_hat = vv / norm(vv);
t_hat = t_hat(:);

% Out-of-plane unit vector (aligned with h)
hh = cross(rr, vv);
h_hat = hh / norm(hh);
h_hat = h_hat(:);

% In-plane normal unit vector (points inward)
n_hat = cross(h_hat, t_hat);
n_hat = n_hat(:);

A = [t_hat, n_hat, h_hat];
a_p_tnh = A' * a_p_car;

% Perturbing acceleration components in TNH [km/s^2]
at = a_p_tnh(1); % Tangential
an = a_p_tnh(2); % Normal (in-plane)
ah = a_p_tnh(3); % Out-of-plane

% Auxiliary quantities
b = a*sqrt(1-e^2);
p = b^2/a;
n = sqrt(mu_E/a^3);
h = n*a*b;
r = p/(1+e*cos(th));
v = sqrt((2*mu_E)/r-mu_E/a);
theta = th + om;

% Gauss's planetary equations
a_dot  = (2 * a^2 * v) / mu_E * at;

e_dot  = (1/v) * (2 * (e + cos(th)) * at - (r/a) * sin(th) * an);

i_dot  = (r * cos(theta)) / h * ah;

OM_dot = (r * sin(theta)) / (h * sin(i)) * ah;

om_dot = 1/(e*v) * (2 * sin(th) * at + (2 * e + r/a * cos(th)) * an) ...
    - (r * sin(theta) * cos(i)) / (h * sin(i)) * ah;

th_dot = h/r^2 - 1/(e*v) * (2 * sin(th) * at + (2 * e + r/a * cos(th)) * an);

dkep = [a_dot; e_dot; i_dot; OM_dot; om_dot; th_dot];
end
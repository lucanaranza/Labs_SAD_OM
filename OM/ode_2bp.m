function ds = ode_2bp(~, ss, mu_E, J2, Re, drag)

% perturbed 2 body problem ode
% 
% PROTOTYPE:
%  ds = ode_2bp(~, ss, mu_E, J2, Re, drag)
%
% INPUT:
%   ~     [-]       time t (not needed)                     [-]
%   ss    [6x1]     state vector [rx; ry; rz; vx; vy; vz]   [km, km/s]
%   mu_E  [1x1]     gravitational parameter                 [km^3/s^2]      
%   J2    [1x1]     second zonal harmonic                   [-]
%   Re    [1x1]     central body radius                     [km]
%   drag  [struct]  atmospheric drag parameters             [-]
%    
% OUTPUT:
%   ds    [6x1]     derivative of the state vector          [km/s, km/s^2]
%                   [vx; vy; vz; ax; ay; az]
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 13-12-26: added atmospheric drag
% 30-11-26: changed variables' names
% 29-11-26: first version

if nargin < 4 || isempty(J2)
    J2 = 0;
end
if nargin < 5 || isempty(Re)
    Re = 0;
end
if nargin < 6
    drag = [];
end

rr = ss(1:3);
vv = ss(4:6);

r = norm(rr);

x = rr(1);
y = rr(2);
z = rr(3);

factor = (3/2) * J2 * mu_E * Re^2 / r^4;
aJ2_x = factor * (x / r) * (5 * (z^2 / r^2) - 1);
aJ2_y = factor * (y / r) * (5 * (z^2 / r^2) - 1);
aJ2_z = factor * (z / r) * (5 * (z^2 / r^2) - 3);

aJ2 = [aJ2_x; aJ2_y; aJ2_z];

if isempty(drag)
    a_drag = [0; 0; 0];
else
    a_drag = atm_drag(rr, vv, Re, drag.omega, drag.cD, drag.A_M);
end

ds = [ vv; 
    (-mu_E / r^3) * rr + aJ2 + a_drag];
end
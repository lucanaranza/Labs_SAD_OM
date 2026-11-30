function ds = ode_2bp(~, ss, mu_E, J2, Re)

% perturbed 2 body problem ode
% 
% PROTOTYPE:
%  ds = ode_2bp(~, ss, mu_E, J2, Re)
%
% INPUT:
%   ~     [-]       time t (not needed)                     [-]
%   ss    [6x1]     state vector [rx; ry; rz; vx; vy; vz]   [km, km/s]
%   mu_E  [1x1]     gravitational parameter                 [km^3/s^2]      
%   J2    [1x1]     second zonal harmonic                   [-]
%   Re    [1x1]     central body radius                     [km]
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
% 30-11-26: change variables' names
% 29-11-26: first version

    if nargin < 5       % unperturbed case
        J2 = 0;
        Re = 0;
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
    
    ds = [ vv; 
          (-mu_E / r^3) * rr + aJ2 ];
end
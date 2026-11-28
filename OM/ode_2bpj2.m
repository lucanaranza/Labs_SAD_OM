function dy = ode_2bpj2(~, y, mu_E, J2, Re)

% perturbed 2 body problem ode
% 
% PROTOTYPE:
%  dy = ode_2bpj2(~, y, mu_E, J2, Re)
%
% INPUT:
%   ~     [-]       time t (not needed)                     [-]
%   y     [6x1]     state vector [rx; ry; rz; vx; vy; vz]   [km, km/s]
%   mu_E  [1x1]     gravitational parameter                 [km^3/s^2]      
%   J2    [1x1]     second zonal harmonic                   [-]
%   Re    [1x1]     central body radius                     [km]
%
% OUTPUT:
%   dy    [6x1]     derivative of the state vector          [km/s, km/s^2]
%                   [vx; vy; vz; ax; ay; az]
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 29-11-26: first version

    if nargin < 5       % unperturbed case
        J2 = 0;
        Re = 0;
    end

    r = y(1:3);
    v = y(4:6);
    
    rnorm = norm(r);
    
    x = r(1);
    y_pos = r(2);
    z = r(3);
    
    factor = (3/2) * J2 * mu_E * Re^2 / rnorm^4;
    aJ2_x = factor * (x / rnorm) * (5 * (z^2 / rnorm^2) - 1);
    aJ2_y = factor * (y_pos / rnorm) * (5 * (z^2 / rnorm^2) - 1);
    aJ2_z = factor * (z / rnorm) * (5 * (z^2 / rnorm^2) - 3);
    
    aJ2 = [aJ2_x; aJ2_y; aJ2_z];
    
    dy = [ v; 
        (-mu_E / rnorm^3) * r + aJ2 ];
end
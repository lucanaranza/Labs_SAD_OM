function aJ2 = acc_J2(rr, mu, J2, Re)

% Compute the perturbing acceleration due to Earth's oblateness
%
% PROTOTYPE:
%  aJ2 = acc_J2(rr, mu, J2, Re)
%
% INPUT:
%  rr    [3x1] or [1x3]   spacecraft position vector in ECI frame     [km]
%  mu    [1x1]            gravitational parameter                     [km^3/s^2]
%  J2    [1x1]            J2 perturbation                             [-]
%  Re    [1x1]            Earth's radius                              [km]
%
% OUTPUT:
%  aJ2       [3x1]   acceleration due to J2 in ECI frame         [km/s^2]
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando

r = norm(rr);

x = rr(1);
y = rr(2);
z = rr(3);

factor = (3/2) * J2 * mu * Re^2 / r^4;
aJ2_x = factor * (x / r) * (5 * (z^2 / r^2) - 1);
aJ2_y = factor * (y / r) * (5 * (z^2 / r^2) - 1);
aJ2_z = factor * (z / r) * (5 * (z^2 / r^2) - 3);

aJ2 = [aJ2_x; aJ2_y; aJ2_z];

end
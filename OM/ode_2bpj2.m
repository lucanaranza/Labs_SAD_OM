function dy = ode_2bpj2(~, y, mu_E, J2, Re)

% INPUTS:
%   ~     time t (not needed)
%   y     state vector [rx; ry; rz; vx; vy; vz]
%   mu_E  gravitational parameter (km^3/s^2)
%   J2    second zonal harmonic (-)
%   Re    central body radius (km)
% OUTPUT:
%   dy    the derivative of the state vector [vx; vy; vz; ax; ay; az]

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
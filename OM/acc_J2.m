function aJ2 = acc_J2(rr, mu, J2, Re)

r = norm(rr);

x = rr(1);
y = rr(2);
z = rr(3);

factor = (3/2) * J2 * mu * Re^2 / r^4;
aJ2_x = factor * (x / r) * (5 * (z^2 / r^2) - 1);
aJ2_y = factor * (y / r) * (5 * (z^2 / r^2) - 1);
aJ2_z = factor * (z / r) * (5 * (z^2 / r^2) - 3);

aJ2 = [aJ2_x; aJ2_y; aJ2_z];
clear
clc

% Data
a = 0.69246456*1e4; % [km]
e = 0.0402;
i = 39; % [deg]
OM = 0;
om = 0;
th = 0;
mu_E = astroConstants(13);
Re = astroConstants(23);
J2 = 0;
omega_E_deg_h = 360 / astroConstants(53); % [deg/h]

T = 2*pi*sqrt(a^3/mu_E);
tspan = 0 : 5*T;

theta_G0 = (18 + 56/60 + 56/3600) * omega_E_deg_h; % [deg]

[r0, v0] = kep2car(a, e, i, OM, om, th, mu_E);

[alpha, delta, long, lat] = groundTrack(r0, v0, theta_G0, tspan, omega_E_deg_h, mu_E, J2, Re);

% Plot
figure()
image([-180,180],[90,-90],imread("EarthTexture.jpg"))
hold on
plot(long,lat,'LineStyle','none','Marker','.')
plot(long(1),lat(1),'Marker','o','LineWidth',3)
plot(long(end),lat(end),'Marker','Square','LineWidth',3)
axis xy
grid on
xlabel('Longitude [deg]')
ylabel('Latitude [deg]')
title('Ground track')
legend('Groundtrack original','Start originale','End original')

%% 

J2 = 0;
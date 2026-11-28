function h = plotOrbit(a, e, i, OM, om, th_i, th_f, dth, mu)
% 3D orbit plot.
% In main script use plotOrbit() instead of plot(), after a figure() and
% using hold on, grid on, etc
%
% PROTOTYPE:
% h = plotOrbit(a, e, i, OM, om, th_i, th_f, dth, mu)
%
% INPUT:
% a     [1x1]  semi-major axis            [km]
% e     [1x1]  eccentricity               [-]
% i     [1x1]  inclination                [rad]
% OM    [1x1]  RAAN                       [rad]
% om    [1x1]  pericenter anomaly         [rad]
% th_i  [1x1]  initial true anomaly       [rad]
% th_f  [1x1]  final true anomaly         [rad]
% dth   [1x1]  true anomaly step size     [rad]
% mu    [1x1]  gravitational parameter    [km^3/s^2]
% 
% OUTPUT:
% h            plot handle                [-]
% 
% CALLED FUNCTIONS:
%  kep2car
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 28-11-26: first version

    if th_f < th_i
        th_f = th_f + 2 * pi;
    end
    
    thetav = [th_i : dth : th_f];     % true anomalies vector
    X = zeros(3, length(thetav));     % preallocation of memory
    
    for ii = 1 : length(thetav)
        X (:, ii) = kep2car(a, e, i, OM, om, thetav(ii), mu);
    end
    
    h = plot3(X(1, :), X(2, :), X(3, :), 'LineWidth', 1.5);
    
    xlabel('x [km]'); 
    ylabel('y [km]'); 
    zlabel('z [km]');
    
    grid on;
    view(3);             % force 3D view
    axis equal
end
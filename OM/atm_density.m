function rho = atm_density(h)
% Compute the density for a given altitude according to an exponential
% model (Vallado, 2022)
%
% PROTOTYPE:
%  rho = atm_density(h)
%
% INPUT:
%  h        [1x1]   altitude [km]
%
% OUTPUT:
%  rho      [1x1]   density  [kg/m^3]
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
%  13-12-26: first version

    % Base altitude h0 [km]
    h0_tab = [
          0;   25;   30;   40;   50;   60;   70;
         80;   90;  100;  110;  120;  130;  140;
        150;  180;  200;  250;  300;  350;  400;
        450;  500;  600;  700;  800;  900; 1000
        ];
    
    % Nominal density rho0 [kg/m^3]
    rho0_tab = [
        1.225;     3.899e-02; 1.774e-02; 3.972e-03; 1.057e-03; 3.206e-04; 8.770e-05;
        1.905e-05; 3.396e-06; 5.297e-07; 9.661e-08; 2.438e-08; 8.484e-09; 3.845e-09;
        2.070e-09; 5.464e-10; 2.789e-10; 7.248e-11; 2.418e-11; 9.158e-12; 3.725e-12;
        1.585e-12; 6.967e-13; 1.454e-13; 3.614e-14; 1.170e-14; 5.245e-15; 3.019e-15
        ];
    
    % Scale height H [km]
    H_tab = [
         7.249;   6.349;   6.682;   7.554;   8.382;   7.714;   6.549;
         5.799;   5.382;   5.877;   7.263;   9.473;  12.636;  16.149;
        22.523;  29.740;  37.105;  45.546;  53.628;  53.298;  58.515;
        60.828;  63.822;  71.835;  88.667; 124.64;  181.05;  268.00
        ];
    
    % Safeguard in case satellite collides with Earth and h<0
    if h < 0 
        h = 0; 
    end
    
    % Find active altitude band index
    i = find(h >= h0_tab, 1, 'last');
    
    % Compute exponential atmospheric density [kg/m^3]
    rho = rho0_tab(i) * exp(-(h-h0_tab(i))/H_tab(i));

end
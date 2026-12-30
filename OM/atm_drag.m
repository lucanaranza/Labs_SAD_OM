function a_drag = atm_drag(rr, vv, R_P, omega_P, cD, A_M)

% Compute the perturbing acceleration due to atmospheric drag in ECI frame
%
% PROTOTYPE:
%  a_drag = atm_drag(rr, vv, R_P, omega_P, cD, A_M)
%
% INPUT:
%  rr        [3x1]   spacecraft position vector in ECI frame     [km]
%  vv        [3x1]   spacecraft velocity vector in ECI frame     [km/s]
%  R_P       [1x1]   Planet radius                               [km]
%  omega_P   [1x1]   planet's angular speed                      [deg/h]
%  cD        [1x1]   drag coefficient                            [-]
%  A_M       [1x1]   area-to-mass ratio                          [m^2/kg]
%
% OUTPUT:
%  a_drag    [3x1]   atmospheric drag acceleration in ECI frame  [km/s^2]
%
% CALLED FUNCTIONS:
%  atm_density
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
%  13-12-26: first version

    % Force r and v as column vectors for no dimensional conflicts
    rr = rr(:);
    vv = vv(:);
    
    % Computing h and call atm_density
    h = norm(rr) - R_P; % [km]
    rho = atm_density(h); % [kg/m^3]
    
    % Planet rotation vector in ECI frame and rad/s for V_rel calculation
    omega_rad_s = deg2rad(omega_P) / 3600; % [rad/s]
    omega_P = [0; 0; omega_rad_s];
    
    % Computing relative velocity vector
    vv_rel = vv - cross(omega_P, rr); % [km/s]
    v_rel = norm(vv_rel);
    
    % Computing drag acceleration
    % 10^3 transforms A/M * rho from m^-1 to km^-1 so the result is in km/s^2
    a_drag = -1/2 * cD * (A_M * rho * 10^3) * v_rel^2 * (vv_rel/v_rel); % [km/s^2]
end
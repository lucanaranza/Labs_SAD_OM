clear
clc

% Data
mu_S = astroConstants(4);
mu_M = astroConstants(14);
r_M = astroConstants(24);

mjd2000_i = date2mjd2000([2030,01,01,00,00,00]);
mjd2000_M = date2mjd2000([2045,01,01,00,00,00]);
mjd2000_f = date2mjd2000([2060,01,01,00,00,00]);

id = 539555;
i_M = 4;
i_E = 3;

[kep_ast, mass_ast, M_ast] = ephAsteroids(mjd2000_i, id);
[kep_E, ksun] = uplanet (mjd2000_M, i_M);
[kep_E, ksun] = uplanet (mjd2000_f, i_E);

figure('Name','Heliocentric trajectories')
h = plotOrbit(kep_ast(1), kep_ast(2), kep_ast(3), kep_ast(4), kep_ast(5), 0, 2*pi, 0.1, mu_S);
hold on
h = plotOrbit(kep_E(1), kep_E(2), kep_E(3), kep_E(4), kep_E(5), 0, 2*pi, 0.1, mu_S);
h = plotOrbit(kep_E(1), kep_E(2), kep_E(3), kep_E(4), kep_E(5), 0, 2*pi, 0.1, mu_S);
grid on
legend('Asteroid','Mars','Earth')



T_A = (2*pi * sqrt(kep_ast(1)^3 / mu_S)) / (24*3600);
T_M = (2*pi * sqrt(kep_E(1)^3 / mu_S)) / (24*3600);
T_E = 2*pi * sqrt(kep_E(1)^3 / mu_S);

T_AM = (T_A * T_M / abs(T_A - T_M)) / (24*3600);
T_ME = (T_M * T_E / abs(T_M - T_E)) / (24*3600);
T_EA = (T_E * T_A / abs(T_E - T_A)) / (24*3600);

%% Times

% Hohmann transfer from asteroid to Mars to estimate time of fly-by
a_t_1 = kep_ast(1)/2 + kep_M(1)/2;
t_t_1 = 2*pi*sqrt(a_t^3/mu_S)



%%

t1_min = date2mjd2000([2030,01,01,00,00,00]);
t1_max = date2mjd2000([2033,01,01,00,00,00]);
t1_span = t1_min:30:t1_max;

tfb_min = date2mjd2000([2033,01,01,00,00,00]);
tfb_max = date2mjd2000([2036,01,01,00,00,00]);
tfb_span = tfb_min:30:tfb_max;

t2_min = date2mjd2000([2034,01,01,00,00,00]);
t2_max = date2mjd2000([2037,01,01,00,00,00]);
t2_span = t2_min:30:t2_max;

orbitType = 0;  % prograde
Nrev  = 0;      % zero-revolution case
Ncase = 0;      % not used for the zero-revolution case
optionsLMR = 0; % no display

DeltaV_tot = NaN(length(t2_span), length(tfb_span), length(t1_span));

for ii = 1 : length(t1_span)
    ii

    % departure planet
    t_A = t1_span(ii);
    [kep_A, mu_sun] = ephAsteroids(t_A, id);
    [rr_A, vv_A] = kep2car(kep_A(1), kep_A(2), kep_A(3), kep_A(4), kep_A(5), kep_A(6), mu_S);

    for jj = 1 : length(tfb_span)

        % fly-by planet
        t_M = tfb_span(jj);
        [kep_M, ~]  = uplanet(t_M, i_M);
        [rr_M, vv_M] = kep2car(kep_M(1), kep_M(2), kep_M(3), kep_M(4), kep_M(5), kep_M(6), mu_S);

        delta_t_AM = (t_M - t_A) * 3600 * 24;
        if delta_t_AM <= 0
            continue
        end

        for kk = 1 : length(t2_span)

            % arrival planet
            t_E = t2_span(kk);
            [kep_E, ~]  = uplanet(t_E, i_E);
            [rr_E, vv_E] = kep2car(kep_E(1), kep_E(2), kep_E(3), kep_E(4), kep_E(5), kep_E(6), mu_S);

            delta_t_ME = (t_E - t_M) * 3600 * 24;
            if delta_t_ME <= 0
                continue
            end

            [~, ~, ~, ERROR, vv_tA, vv_tM_i, ~, ~] = lambertMR(rr_A, rr_M, ...
                delta_t_AM, mu_S, orbitType, Nrev, Ncase, optionsLMR);
            vv_tA = vv_tA';
            vv_tM_i = vv_tM_i';

            if ERROR ~= 0
                continue
            end

            delta_v1 = vv_tA - vv_A;    
            v_inf_i = vv_M - vv_tM_i;

            [~, ~, ~, ERROR, vv_tM_f, vv_tE, ~, ~] = lambertMR(rr_M, rr_E, ...
                delta_t_ME, mu_S, orbitType, Nrev, Ncase, optionsLMR);
            vv_tM_f = vv_tM_f';
            vv_tE = vv_tE';

            if ERROR ~= 0
                continue
            end

            v_inf_f = vv_tM_f - vv_M;    
            delta_v2 = vv_tE - vv_E;

            DeltaV_tot(kk, jj, ii) = norm(delta_v1) + norm(delta_v2);
        end
    end
end

[DeltaV_opt, idx] = min(DeltaV_tot(:), [], 'omitnan')
[kk_opt, jj_opt, ii_opt] = ind2sub(size(DeltaV_tot), idx)


t1_opt = mjd20002date(t1_span(ii_opt))
tfb_opt = mjd20002date(tfb_span(jj_opt))
t2_opt = mjd20002date(t2_span(kk_opt))
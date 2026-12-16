function [DeltaV_opt, DELTAV, DELTAT, h_p, VV_INF] = mission_cost(id_A, id_P1, id_P2, t1_min, t1_max, tfb_min, tfb_max, t2_min, t2_max, dt)
% design a trajectory with flyby with the following steps:
%   asteroid id_A --> planet id_P1 --> planet id_P2
%
% PROTOTYPE:
%  [DeltaV_opt, DELTAV, DELTAT, h_p, VV_INF] = mission_cost(id_A, id_P1, id_P2, t1_min, t1_max, tfb_min, tfb_max, t2_min, t2_max, dt)
%
% INPUT:
% id_A        [int]               asteorid's id according to ephAsteroids (departure)
% id_P1       [int]               planet1 id according to uplanet (flyby)
% id_P2       [int]               planet2 id according to uplanet (arrival)
% t1_min      [1x6]               departure window start  [yyyy mm dd hh mm ss]
% t1_max      [1x6]               departure window end    [yyyy mm dd hh mm ss]
% tfb_min     [1x6]               fly-by window start     [yyyy mm dd hh mm ss]
% tfb_max     [1x6]               fly-by window end       [yyyy mm dd hh mm ss]
% t2_min      [1x6]               arrival window start    [yyyy mm dd hh mm ss]
% t2_max      [1x6]               arrival window end      [yyyy mm dd hh mm ss]
% dt          [1x1]       [day]   timestep (number of days)
%
% OUTPUT:
% DeltaV_opt  [1x1]       [km/s]  propellant cost
% DELTAV      [3x3]       [km/s]  [deltav1; 0 deltav_fb 0; deltav2]
% DELTAT      [3x6]               maneuver times [yyyy mm dd hh mm ss]
% h_p         [1x1]       [km]    pericenter altitude of the hyperbola
% VV_INF      [2x3]       [km/s]  [vv_inf_i; vv_inf_f]
%
% All outputs are NaN if no feasible trajectory is found.
%
% CALLED FUNCTIONS:
%  astroConstants, date2mjd2000, ephAsteroids, uplanet, kep2car, lambertMR,
%  mjd20002date, powered_flyby
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 16-12-26: fixed array dimensions and handling of infeasible cases
% 15-12-26: general cleanup
% 14-12-26: added outputs and printed values
% 11-12-26: added powered fly-by
% 10-12-26: first version

    % Lambert problem settings
    orbitType  = 0;  % prograde
    Nrev       = 0;  % zero-revolution case
    Ncase      = 0;  % not used for the zero-revolution case
    optionsLMR = 0;  % no display

    mu_S = astroConstants(4);   % Sun gravity constant

    t1_span  = date2mjd2000(t1_min)  : dt : date2mjd2000(t1_max);
    tfb_span = date2mjd2000(tfb_min) : dt : date2mjd2000(tfb_max);
    t2_span  = date2mjd2000(t2_min)  : dt : date2mjd2000(t2_max);

    % Best solution found so far (NaN = none)
    DeltaV_opt = Inf;
    DELTAV     = NaN(3, 3);
    DELTAT     = NaN(3, 6);
    h_p        = NaN;
    VV_INF     = NaN(2, 3);

    for ii = 1 : length(t1_span)

        % departure asteroid
        t_A = t1_span(ii);
        [kep_A, ~]   = ephAsteroids(t_A, id_A);
        [rr_A, vv_A] = kep2car(kep_A(1), kep_A(2), kep_A(3), kep_A(4), kep_A(5), kep_A(6), mu_S);

        for jj = 1 : length(tfb_span)

            % fly-by planet
            t_P1 = tfb_span(jj);
            delta_t1 = (t_P1 - t_A) * 3600 * 24;
            if delta_t1 <= 0
                continue
            end

            [kep_P1, ~]    = uplanet(t_P1, id_P1);
            [rr_P1, vv_P1] = kep2car(kep_P1(1), kep_P1(2), kep_P1(3), kep_P1(4), kep_P1(5), kep_P1(6), mu_S);

            % first Lambert arc
            [~, ~, ~, ERROR, vv_tA, vv_tP1_i] = lambertMR(rr_A, rr_P1, ...
                delta_t1, mu_S, orbitType, Nrev, Ncase, optionsLMR);
            if ERROR ~= 0
                continue
            end

            dv1  = vv_tA(:) - vv_A(:);          % departure deltaV
            vv_inf_i = vv_tP1_i(:) - vv_P1(:); 

            for kk = 1 : length(t2_span)

                % arrival planet
                t_P2 = t2_span(kk);
                delta_t2 = (t_P2 - t_P1) * 3600 * 24;
                if delta_t2 <= 0
                    continue
                end
<<<<<<< HEAD

                [kep_P2, ~]    = uplanet(t_P2, id_P2);
                [rr_P2, vv_P2] = kep2car(kep_P2(1), kep_P2(2), kep_P2(3), kep_P2(4), kep_P2(5), kep_P2(6), mu_S);

                % second Lambert arc
                [~, ~, ~, ERROR, vv_tP1_f, vv_tP2] = lambertMR(rr_P1, rr_P2, ...
                    delta_t2, mu_S, orbitType, Nrev, Ncase, optionsLMR);
                if ERROR ~= 0
                    continue
                end
=======
    
                [~, ~, ~, ERROR, vv_tA, vv_tP1_i, ~, ~] = lambertMR(rr_A, rr_P1, ...
                    delta_t1, mu_S, orbitType, Nrev, Ncase, optionsLMR);
                vv_tA    = vv_tA';
                vv_tP1_i = vv_tP1_i';
    
                if ERROR ~= 0
                    continue
                end
    
                dv1_vec = vv_tA - vv_A;
                delta_v1(kk, jj, ii, :) = dv1_vec;
                vv_inf_i = vv_tP1_i - vv_P1;
                vv_inf_initial(kk, jj, ii, :) = vv_inf_i;

                [~, ~, ~, ERROR, vv_tP1_f, vv_tP2, ~, ~] = lambertMR(rr_P1, rr_P2, ...
                    delta_t2, mu_S, orbitType, Nrev, Ncase, optionsLMR);
                vv_tP1_f = vv_tP1_f';
                vv_tP2   = vv_tP2';

                if ERROR ~= 0
                    continue
                end

                vv_inf_f = vv_tP1_f - vv_P1;
                vv_inf_final(kk, jj, ii, :) = vv_inf_f;
                dv2_vec = vv_tP2 - vv_P2;
                delta_v2(kk, jj, ii, :) = dv2_vec;

                DeltaV_tot(kk, jj, ii)   = norm(dv1_vec) + norm(dv2_vec);
                delta_v1_opt(kk, jj, ii) = norm(dv1_vec);
                delta_v2_opt(kk, jj, ii) = norm(dv2_vec);
>>>>>>> 068c522edd4e6dc7a0552cb1e8fbb38b226cedf4

                vv_inf_f = vv_tP1_f(:) - vv_P1(:); 
                dv2  = vv_tP2(:) - vv_P2(:);     % arrival deltaV

                [deltaV_fb, h_p_current] = powered_flyby(vv_inf_i, vv_inf_f, id_P1);
                if isnan(deltaV_fb)
                    continue
                end

                dv_total = norm(dv1) + deltaV_fb + norm(dv2);

                if dv_total < DeltaV_opt
                    DeltaV_opt = dv_total;
                    DELTAV     = [dv1'; 0, deltaV_fb, 0; dv2'];
                    DELTAT     = [mjd20002date(t_A); mjd20002date(t_P1); mjd20002date(t_P2)];
                    h_p        = h_p_current;
                    VV_INF     = [vv_inf_i'; vv_inf_f'];
                end
            end
        end
    end
<<<<<<< HEAD

    if isinf(DeltaV_opt)
        DeltaV_opt = NaN;
        warning('No feasible trajectory found in the given windows')
        return
    end

=======
    
    [DeltaV_opt, idx] = min(DeltaV_tot(:), [], 'omitnan');
    [kk_opt, jj_opt, ii_opt] = ind2sub(size(DeltaV_tot), idx);
    
    t1_opt  = mjd20002date(t1_span(ii_opt));
    tfb_opt = mjd20002date(tfb_span(jj_opt));
    t2_opt  = mjd20002date(t2_span(kk_opt));
    deltaV_fb = deltaV_fb(kk_opt,jj_opt,ii_opt);
    delta_v1_opt = delta_v1_opt(kk_opt,jj_opt,ii_opt);
    delta_v1 = squeeze(delta_v1(kk_opt,jj_opt,ii_opt,:));
    delta_v2_opt = delta_v2_opt(kk_opt,jj_opt,ii_opt);
    delta_v2 = squeeze(delta_v2(kk_opt,jj_opt,ii_opt,:));
    h_p = h_p(kk_opt,jj_opt,ii_opt);
    vv_inf_initial = squeeze(vv_inf_initial(kk_opt,jj_opt,ii_opt,:));
    vv_inf_final = squeeze(vv_inf_final(kk_opt,jj_opt,ii_opt,:));
 
>>>>>>> 068c522edd4e6dc7a0552cb1e8fbb38b226cedf4
    % --- Display ---
    fprintf('%-26s %.3f km/s\n', 'Minimum Delta V:', DeltaV_opt);
    fprintf('%-26s %.3f km/s\n', 'Departure Delta V:', norm(DELTAV(1, :)));
    fprintf('%-26s %.3f km/s\n', 'Powered manoeuvre Delta V:', DELTAV(2, 2));
    fprintf('%-26s %.3f km/s\n', 'Arrival Delta V:', norm(DELTAV(3, :)));
    fprintf('%-26s %04d-%02d-%02d %02d:%02d:%02.0f\n', 'Departure:', DELTAT(1, :));
    fprintf('%-26s %04d-%02d-%02d %02d:%02d:%02.0f\n', 'Fly-By:', DELTAT(2, :));
    fprintf('%-26s %04d-%02d-%02d %02d:%02d:%02.0f\n', 'Arrival:', DELTAT(3, :));
    fprintf('%-26s %.3f km\n', 'Pericentre:', h_p);

end
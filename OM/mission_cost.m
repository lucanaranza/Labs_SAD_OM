function [DeltaV_opt,delta_v1,delta_v2,t1_opt,tfb_opt,t2_opt, h_p, vv_inf_initial, vv_inf_final, deltaV_fb] = mission_cost(id_A, id_P1, id_P2, t1_min, t1_max, tfb_min, tfb_max,t2_min, t2_max, dt)
% design a trajectory with flyby with the following steps:
%   asteroid id_A --> planet id_P1 --> planet id_P2
% 
% PROTOTYPE:
%  DeltaV_opt = mission_cost(id_A, id_P1, id_P2, t1_min, t1_max, tfb_min, tfb_max,t2_min, t2_max, dt)
%
% INPUT:
% id_A        [int]               asteorid's id according to ephAsteroids (departure)
% id_P1       [int]               planet1 id according to uplanet (flyby)
% id_p2       [int]               planet2 id according to uplanet (arrival)
% t1_min      [6x1]               departure window start  [yyyy mm dd hh mm ss]
% t1_max      [6x1]               departure window end    [yyyy mm dd hh mm ss]
% tfb_min     [6x1]               fly-by window start     [yyyy mm dd hh mm ss]
% tfb_max     [6x1]               fly-by window end       [yyyy mm dd hh mm ss]
% t2_min      [6x1]               arrival window start    [yyyy mm dd hh mm ss]
% t2_max      [6x1]               arrival window end      [yyyy mm dd hh mm ss]
% dt          [1x1]       [day]   timestep (number of days)
% plot_flag   [bool]              0: no plot, 1: plot
%
% OUTPUT:
% DeltaV_opt  [1x1]       [km/s]  propellant cost
% t1_opt      [1x6]               departure time    [yyyy mm dd hh mm ss]
% tfb_opt     [1x6]               fly-by time       [yyyy mm dd hh mm ss]
% t2_opt      [1x6]               arrival time      [yyyy mm dd hh mm ss]
%
% CALLED FUNCTIONS:
%  date2mjd2000, ephAsteroids, uplanet, kep2car, lambertMR, mjd20002date,
%  powered_flyby
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 14-12-26: added outputs and printed values
% 11-12-26: added powered fly-by
% 10-12-26: first version
    
    % Lambert problem settings
    orbitType = 0;  % prograde
    Nrev  = 0;      % zero-revolution case
    Ncase = 0;      % not used for the zero-revolution case
    optionsLMR = 0; % no display

    % tolerance for unpowered fly-by
    tol = 1e-4;

    mu_S = astroConstants(4);   % Sun gravity constant
    
    t1_min  = date2mjd2000(t1_min);
    t1_max  = date2mjd2000(t1_max);
    t1_span = [t1_min : dt : t1_max];
    
    tfb_min  = date2mjd2000(tfb_min);
    tfb_max  = date2mjd2000(tfb_max);
    tfb_span = [tfb_min : dt : tfb_max];
    
    t2_min  = date2mjd2000(t2_min);
    t2_max  = date2mjd2000(t2_max);
    t2_span = [t2_min : dt : t2_max];
    
    DeltaV_tot = NaN(length(t2_span), length(tfb_span), length(t1_span));
    deltaV_fb = NaN(length(t2_span), length(tfb_span), length(t1_span));
    delta_v1_opt = NaN(length(t2_span), length(tfb_span), length(t1_span));
    delta_v1 = NaN(length(t2_span), length(tfb_span), length(t1_span),3);
    delta_v2_opt = NaN(length(t2_span), length(tfb_span), length(t1_span));
    delta_v2 = NaN(length(t2_span), length(tfb_span), length(t1_span),3);
    h_p = NaN(length(t2_span), length(tfb_span), length(t1_span));
    vv_inf_initial = NaN(length(t2_span), length(tfb_span), length(t1_span),3);
    vv_inf_final = NaN(length(t2_span), length(tfb_span), length(t1_span),3);
    
    for ii = 1 : length(t1_span)
    
        % departure asteroid
        t_A = t1_span(ii);
        [kep_A, ~]   = ephAsteroids(t_A, id_A);
        [rr_A, vv_A] = kep2car(kep_A(1), kep_A(2), kep_A(3), kep_A(4), kep_A(5), kep_A(6), mu_S);
    
        for jj = 1 : length(tfb_span)
    
            % fly-by planet
            t_P1 = tfb_span(jj);
            [kep_P1, ~]    = uplanet(t_P1, id_P1);
            [rr_P1, vv_P1] = kep2car(kep_P1(1), kep_P1(2), kep_P1(3), kep_P1(4), kep_P1(5), kep_P1(6), mu_S);
    
            delta_t1 = (t_P1 - t_A) * 3600 * 24;
            if delta_t1 <= 0
                continue
            end
    
            for kk = 1 : length(t2_span)
    
                % arrival planet
                t_P2 = t2_span(kk);
                [kep_P2, ~]    = uplanet(t_P2, id_P2);
                [rr_P2, vv_P2] = kep2car(kep_P2(1), kep_P2(2), kep_P2(3), kep_P2(4), kep_P2(5), kep_P2(6), mu_S);
    
                delta_t2 = (t_P2 - t_P1) * 3600 * 24;
                if delta_t2 <= 0
                    continue
                end
    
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

                if abs(norm(vv_inf_i) - norm(vv_inf_f)) >= tol   % powered fly-by

                    [deltaV_fb(kk,jj,ii),h_p(kk,jj,ii)] = powered_flyby(vv_inf_i, vv_inf_f, id_P1);
                    if isnan(deltaV_fb(kk,jj,ii))
                        DeltaV_tot(kk, jj, ii) = NaN;   % infeasible fly-by
                        continue
                    end

                    DeltaV_tot(kk, jj, ii) = DeltaV_tot(kk, jj, ii) + deltaV_fb(kk,jj,ii);
                end
            end
        end

        if all(isnan(DeltaV_tot(:)))
            warning('No feasible trajectory found in the given windows')
            DeltaV_opt = NaN;
            return
        end
    end
    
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
 
    % --- Display ---
    fprintf('%-26s %.3f km/s\n', 'Minimum Delta V:', DeltaV_opt);
    fprintf('%-26s %.3f km/s\n', 'Departure Delta V:', delta_v1_opt);
    fprintf('%-26s %.3f km/s\n', 'Powered manoeuvre Delta V:', deltaV_fb);
    fprintf('%-26s %.3f km/s\n', 'Arrival Delta V:', delta_v2_opt);
    fprintf('%-26s %04d-%02d-%02d %02d:%02d:%02d\n', 'Departure:', t1_opt);
    fprintf('%-26s %04d-%02d-%02d %02d:%02d:%02d\n', 'Fly-By:', tfb_opt);
    fprintf('%-26s %04d-%02d-%02d %02d:%02d:%02d\n', 'Arrival:', t2_opt);
    fprintf('%-26s %.3f km\n', 'Pericentre:', h_p);

end
function DeltaV_opt = pork_chop(ibody1, ibody2, t1_min, t1_max, t2_min, t2_max, dt, v_inf, plot_flag)
% design a direct transfer trajectory between 2 planets
% 
% PROTOTYPE:
%  DeltaV_opt = pork_chop(ibody1, ibody2, t1_min, t1_max, t2_min, t2_max, v_inf, plot_flag)
%
% INPUT:
% ibody1      [int]               planet1 id according to uplanet
% ibody2      [int]               planet2 id according to uplanet
% t1_min      [6x1]               launch window start     [yyyy mm dd hh mm ss]
% t1_max      [6x1]               launch window end       [yyyy mm dd hh mm ss]
% t2_min      [6x1]               arrival window start    [yyyy mm dd hh mm ss]
% t2_max      [6x1]               arrival window end      [yyyy mm dd hh mm ss]
% dt          [1x1]       [day]   timestep (number of days)
% v_inf       [1x1]       [km/s]  maximum excess velocity from launcher
% plot_flag   [bool]              0: no plot, 1: plot
%
% OUTPUT:
% DeltaV_opt  [1x1]       [km/s]  propellant cost
%
% CALLED FUNCTIONS:
%  date2mjd2000, uplanet, kep2car, lambertMR, mjd20002date
%
% CONTRIBUTORS:
%  Abbondi      Anna
%  Benassuti    Irene
%  Naranza      Luca
%  Romas        Codrut-Fernando
%
% VERSIONS:
% 28-11-26: first version
    
    % lambert problem setting
    orbitType = 0;  % prograde
    Nrev  = 0;      % zero-revolution case
    Ncase = 0;      % not used for the zero-revolution case
    optionsLMR = 0; % no display
    
    t1_min_mjd2000 = date2mjd2000(t1_min);
    t1_max_mjd2000 = date2mjd2000(t1_max);
    t2_min_mjd2000 = date2mjd2000(t2_min);
    t2_max_mjd2000 = date2mjd2000(t2_max);

    if ~exist('dt', 'var') || isempty(dt)
        dt = 1;
    end
    
    t1_span = [t1_min_mjd2000 : dt : t1_max_mjd2000];  
    t2_span = [t2_min_mjd2000 : dt : t2_max_mjd2000];  
    
    DeltaV_tot = NaN(length(t2_span), length(t1_span));
    
    for ii = 1 : length(t1_span)
    
        % departure planet
        t1 = t1_span(ii);
        [kep1, mu_sun] = uplanet(t1, ibody1);
        [rr1, vv1] = kep2car(kep1(1), kep1(2), kep1(3), kep1(4), kep1(5), kep1(6), mu_sun);
    
        for jj = 1 : length(t2_span)
    
            % arrival planet
            t2 = t2_span(jj);
            [kep2, ~]  = uplanet(t2, ibody2);
            [rr2, vv2] = kep2car(kep2(1), kep2(2), kep2(3), kep2(4), kep2(5), kep2(6), mu_sun);
    
            delta_t = (t2 - t1) * 3600 * 24;    % [s] 
            if delta_t <= 0
                continue
            end
    
            [~, ~, ~, ERROR, vv_t1, vv_t2, ~, ~] = lambertMR(rr1, rr2, ...
                                    delta_t, mu_sun, orbitType, Nrev, Ncase, optionsLMR);
            vv_t1 = vv_t1';
            vv_t2 = vv_t2';
    
            if ERROR ~= 0
                continue
            end
    
            delta_v1 = vv_t1 - vv1;    
            delta_v2 = vv2 - vv_t2;
            
            % maximum v of the launcher
            if exist('v_inf', 'var') && ~isempty(v_inf)
                if norm(delta_v1) > v_inf
                    continue
                end
            end
    
            DeltaV_tot(jj, ii) = norm(delta_v1) + norm(delta_v2);
        end
    end
    
    [DeltaV_opt, idx] = min(DeltaV_tot(:), [], 'omitnan');
    [jj_opt, ii_opt] = ind2sub(size(DeltaV_tot), idx);
    
    t1_opt      = t1_span(ii_opt);              % [mjd2000] departure
    t2_opt      = t2_span(jj_opt);              % [mjd2000] arrival
    delta_t_opt = t2_opt - t1_opt;
    
    date_dep = mjd20002date(t1_opt);            % [yy mm dd hh mm ss]
    date_arr = mjd20002date(t2_opt);
    
    % --- Display ---
    fprintf('Minimum Delta V: %.3f km/s\n', DeltaV_opt);
    fprintf('Departure: %04d-%02d-%02d\n', date_dep(1:3));
    fprintf('Arrival:   %04d-%02d-%02d\n', date_arr(1:3));
    fprintf('Time of Flight: %d days\n', delta_t_opt);

    % --- Plot ---
    if exist('plot_flag', 'var') && ~isempty(plot_flag) && plot_flag == 1

        figure()
        hold on
        levels = DeltaV_opt + (0 : 1 : 15);

        [C, h] = contour(t1_span, t2_span, DeltaV_tot, levels, 'LineWidth', 1.5);
        clabel(C, h, levels(1:2:end), 'FontSize', 8, 'LabelSpacing', 400);
        colormap(parula)
        cb = colorbar;
        cb.Label.String = '\Delta v_{TOT} [km/s]';
        clim([DeltaV_opt DeltaV_opt+15])          

        [T1, T2] = meshgrid(t1_span, t2_span);
        DT = T2 - T1; 
        DT(DT <= 0) = NaN;

        dt_step = 50;                                
        dt_levels = [ceil(min(DT(:))/dt_step) * dt_step : dt_step : max(DT(:))];

        [C2, h2] = contour(t1_span, t2_span, DT, dt_levels, ...
            '--', 'LineColor', [0.4 0.4 0.4], 'LineWidth', 0.6);
        clabel(C2, h2, 'FontSize', 7, 'Color', [0.3 0.3 0.3], 'LabelSpacing', 500);

        plot(t1_opt, t2_opt, 'rp', 'MarkerSize', 12, 'MarkerFaceColor', 'r')

        xlabel("t_1 [MJD2000]")
        ylabel("t_2 [MJD2000]")
        title("Porkchop Plot (\Delta v_{TOT} [km/s]) - dashed: iso-dt [days]")
        grid on
        hold off
    end
end
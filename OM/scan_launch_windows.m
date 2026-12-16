function [t1_dates, dv_min, t1_best, tfb_best, t2_best] = scan_launch_windows( ...
    id_A, id_P1, id_P2, mjd_start, mjd_end, ToF1_bounds, ToF2_bounds, dt_dep, dt_grid)

ToF1_min = floor(ToF1_bounds(1));
ToF1_max = ceil(ToF1_bounds(2));
ToF2_min = floor(ToF2_bounds(1));
ToF2_max = ceil(ToF2_bounds(2));

% Departure grid (trimmed so arrival cannot exceed mjd_end)
t1_span = mjd_start : dt_dep : (mjd_end - ToF1_min - ToF2_min);
n = length(t1_span);

% Preallocation
dv_min = NaN(1, n);
t1_mat = NaN(n, 6);
tfb_mat = NaN(n, 6);
t2_mat = NaN(n, 6);

for ii = 1:n
    t1_mjd = t1_span(ii);
    t1_d = mjd20002date(t1_mjd);
    t1_mat(ii,:) = t1_d;
    
    % Fly-by Asteroid to Mars
    tfb_lo = mjd20002date(t1_mjd + ToF1_min);
    tfb_hi = mjd20002date(min(mjd_end - ToF2_min, t1_mjd + ToF1_max));

    % Mars to Earth
    t2_lo = mjd20002date(t1_mjd + ToF1_min + ToF2_min);
    t2_hi = mjd20002date(min(mjd_end, t1_mjd + ToF1_max + ToF2_max));

    try
        % evalc silences mission_cost prints during the scan
<<<<<<< HEAD
        [~, dv_i, ~, DELTAT] = evalc( ...
            'mission_cost(id_A, id_P1, id_P2, t1_d, t1_d, tfb_lo, tfb_hi, t2_lo, t2_hi, dt_grid)');dv_min(ii)    = dv_i;
        dv_min(ii) = squeeze(dv_i);
        tfb_mat(ii,:) = DELTAT(2, :);
        t2_mat(ii,:)  = DELTAT(3, :);
=======
        [~, dv_i, ~, ~, ~, tfb_i, t2_i] = evalc( ...
            'mission_cost(id_A, id_P1, id_P2, t1_d, t1_d, tfb_lo, tfb_hi, t2_lo, t2_hi, dt_grid)');
        dv_min(ii) = squeeze(dv_i);
        tfb_mat(ii,:) = tfb_i;
        t2_mat(ii,:) = t2_i;
>>>>>>> 068c522edd4e6dc7a0552cb1e8fbb38b226cedf4
    catch
        % No feasible trajectory found for this departure epoch
        dv_min(ii) = NaN;
    end
end

% Convert departure dates for plotting and extract global minimum
t1_dates = datetime(t1_mat);

[~, idx] = min(dv_min, [], 'omitnan');
t1_best  = t1_mat(idx, :);
tfb_best = tfb_mat(idx, :);
t2_best  = t2_mat(idx, :);
end
function [multi_funnel_results] = fit_multi_epoch_funnels(gwl_grid, pumping_data, precip_data, params, time_vec)
% FIT_MULTI_EPOCH_FUNNELS Fits 3D Inverted Gaussian Depletion Funnels across
% distinct hydrological epochs to capture the spatiotemporal evolution of
% groundwater drawdown and its coupling with groundwater abstraction.
%
% Inputs:
%   gwl_grid     - 3D array [nx, ny, nt] of downscaled GWL anomalies (cm)
%   pumping_data - 3D array [nx, ny, nt] of groundwater pumping flux
%   precip_data  - 3D array [nx, ny, nt] of precipitation flux
%   params       - Project parameters struct (.bbox, .target_res, .out_dir)
%   time_vec     - [nt x 1] vector of decimal years (optional)
%
% Outputs:
%   multi_funnel_results - Struct containing:
%       .epochs - Struct array with parameters, fitted surfaces, and trends for each epoch
%       .summary_table - MATLAB Table of comparative geometric parameters across epochs

    disp('=== Starting Multi-Epoch 3D Depletion Funnel Modeling ===');
    
    [nx, ny, nt] = size(gwl_grid);
    
    % Default time vector if not provided (2002.3 to 2021.9)
    if nargin < 5 || isempty(time_vec)
        time_vec = linspace(2002.25, 2021.99, nt)';
    else
        time_vec = time_vec(:);
    end
    
    % Ensure output table directory exists
    tab_dir = fullfile(params.out_dir, 'tables');
    if ~exist(tab_dir, 'dir'), mkdir(tab_dir); end
    
    %% 1. Define Hydrological Epochs
    % Epoch 1: 2003-2008 (Intensive Boro rice boom & unconstrained tube-well expansion)
    % Epoch 2: 2009-2014 (Intermediate transition & state water policy/check-dam interventions)
    % Epoch 3: 2015-2021 (Recent GRACE-FO era & climate variability)
    % Overall: Complete 2002-2021 observation window
    
    epoch_defs = {
        'Epoch 1 (2003-2008)', 2003.0, 2008.999;
        'Epoch 2 (2009-2014)', 2009.0, 2014.999;
        'Epoch 3 (2015-2021)', 2015.0, 2021.999;
        'Overall (2002-2021)', min(time_vec), max(time_vec)
    };
    
    num_epochs = size(epoch_defs, 1);
    multi_funnel_results = struct();
    multi_funnel_results.epochs = struct([]);
    
    table_names = {};
    table_years = {};
    table_lon = [];
    table_lat = [];
    table_A = [];
    table_sig_x = [];
    table_sig_y = [];
    table_vol_loss = [];
    table_mean_pump = [];
    table_liang_pump = [];
    table_liang_precip = [];
    
    [X_grid, Y_grid] = ndgrid(1:nx, 1:ny);
    lon_coords = params.bbox(3) : params.target_res : params.bbox(4);
    lat_coords = params.bbox(1) : params.target_res : params.bbox(2);
    mean_lat = mean(params.bbox(1:2));
    dx_km = params.target_res * 111.32 * cosd(mean_lat);
    dy_km = params.target_res * 111.32;
    pixel_area_km2 = dx_km * dy_km;
    
    %% 2. Process Each Epoch
    for e = 1:num_epochs
        e_name  = epoch_defs{e, 1};
        e_start = epoch_defs{e, 2};
        e_end   = epoch_defs{e, 3};
        
        fprintf('\n--- Analyzing %s (%.1f to %.1f) ---\n', e_name, e_start, e_end);
        
        idx_e = find(time_vec >= e_start & time_vec <= e_end);
        if length(idx_e) < 12
            % Fallback for safety if timeseries is truncated
            idx_e = round(linspace(1, nt, floor(nt/3)));
        end
        
        gwl_sub = gwl_grid(:, :, idx_e);
        nt_sub = length(idx_e);
        
        % Calculate spatial linear trend rate (cm/year) for this epoch
        trend_map = zeros(nx, ny);
        t_sub_years = (time_vec(idx_e) - time_vec(idx_e(1)));
        X_design = [ones(nt_sub, 1), t_sub_years];
        
        for i = 1:nx
            for j = 1:ny
                y_pixel = squeeze(gwl_sub(i, j, :));
                valid = ~isnan(y_pixel);
                if sum(valid) > 6
                    beta = X_design(valid, :) \ y_pixel(valid);
                    trend_map(i, j) = beta(2); % cm/year
                else
                    trend_map(i, j) = NaN;
                end
            end
        end
        
        % Prepare data for 3D Inverted Gaussian Optimization
        valid_mask = ~isnan(trend_map);
        x_data = [X_grid(valid_mask), Y_grid(valid_mask)];
        z_data = trend_map(valid_mask);
        
        if isempty(z_data)
            warning('No valid trends in %s. Skipping.', e_name);
            continue;
        end
        
        % Initial guesses
        [min_val, min_idx] = min(z_data);
        x0_init = x_data(min_idx, 1);
        y0_init = x_data(min_idx, 2);
        Z0_init = median(z_data);
        A_init  = max(1.0, Z0_init - min_val);
        sig_x_init = max(2.0, nx / 8.0);
        sig_y_init = max(2.0, ny / 8.0);
        
        theta0 = [A_init, x0_init, y0_init, sig_x_init, sig_y_init, Z0_init];
        lb = [0, 1, 1, 0.5, 0.5, min(z_data) - 50];
        ub = [500, nx, ny, nx, ny, max(z_data) + 50];
        
        % Inverted Gaussian model: f(x,y) = -A * exp(-((x-x0)^2/(2*sx^2) + (y-y0)^2/(2*sy^2))) + Z0
        fun_gauss = @(th, xd) -th(1) * exp( - ( (xd(:,1) - th(2)).^2 ./ (2*th(4)^2) + (xd(:,2) - th(3)).^2 ./ (2*th(5)^2) ) ) + th(6);
        
        try
            options = optimoptions('lsqcurvefit', 'Display', 'off');
            th_opt = lsqcurvefit(fun_gauss, theta0, x_data, z_data, lb, ub, options);
        catch
            obj_f = @(th) sum((fun_gauss(th, x_data) - z_data).^2);
            th_opt = fminsearch(obj_f, theta0);
        end
        
        A_opt   = th_opt(1);
        x0_opt  = th_opt(2);
        y0_opt  = th_opt(3);
        sig_x_px= th_opt(4);
        sig_y_px= th_opt(5);
        Z0_opt  = th_opt(6);
        
        % Convert spread to kilometers
        sig_x_km = sig_x_px * dx_km;
        sig_y_km = sig_y_px * dy_km;
        
        % Calculate Volumetric Storage Loss Rate (km^3/year)
        % Integral over full plane: 2*pi*A*sig_x*sig_y
        A_km = A_opt * 1e-5; % cm to km
        vol_loss_km3_yr = 2 * pi * A_km * sig_x_px * sig_y_px * pixel_area_km2;
        
        % Interpolate Epicenter to Geographic Longitude/Latitude
        if ~isnan(x0_opt) && ~isnan(y0_opt)
            center_lon = interp1(1:length(lon_coords), lon_coords, x0_opt, 'linear', 'extrap');
            center_lat = interp1(1:length(lat_coords), lat_coords, y0_opt, 'linear', 'extrap');
        else
            center_lon = NaN; center_lat = NaN;
        end
        
        % Generate full fitted continuous 2D surface for visualization
        fitted_surface = -A_opt * exp( - ( (X_grid - x0_opt).^2 ./ (2*sig_x_px^2) + (Y_grid - y0_opt).^2 ./ (2*sig_y_px^2) ) ) + Z0_opt;
        
        % Coupling with Pumping & Liang Causality for this Epoch
        mean_pumping_epoch = NaN;
        mean_liang_pump = NaN;
        mean_liang_precip = NaN;
        
        if ~isempty(pumping_data)
            pump_sub = pumping_data(:, :, idx_e);
            mean_pump_map = mean(pump_sub, 3, 'omitnan');
            mean_pumping_epoch = mean(mean_pump_map(:), 'omitnan');
            
            % Compute epoch-specific Liang causality using regional trajectories
            if ~isempty(precip_data)
                precip_sub = precip_data(:, :, idx_e);
                try
                    gwl_1d = squeeze(mean(gwl_sub, [1, 2], 'omitnan'));
                    p_1d   = squeeze(mean(precip_sub, [1, 2], 'omitnan'));
                    w_1d   = squeeze(mean(pump_sub, [1, 2], 'omitnan'));
                    
                    mean_liang_precip = compute_liang_1d(gwl_1d, p_1d);
                    mean_liang_pump   = compute_liang_1d(gwl_1d, w_1d);
                catch
                    % If sub-series is short, fallback gracefully
                end
            end
        end
        
        % Print findings
        fprintf('  Epicenter: (%.3f°E, %.3f°N)\n', center_lon, center_lat);
        fprintf('  Max Depletion Rate (A): %.2f cm/yr\n', A_opt);
        fprintf('  Radial Spread: \\sigma_x = %.1f km, \\sigma_y = %.1f km\n', sig_x_km, sig_y_km);
        fprintf('  Volumetric Storage Depletion: %.4f km^3/yr\n', vol_loss_km3_yr);
        fprintf('  Liang Info Flow: Pump->GWL = %.4f, Precip->GWL = %.4f\n', mean_liang_pump, mean_liang_precip);
        
        % Store in results struct
        multi_funnel_results.epochs(e).name = e_name;
        multi_funnel_results.epochs(e).start_year = e_start;
        multi_funnel_results.epochs(e).end_year = e_end;
        multi_funnel_results.epochs(e).trend_map = trend_map;
        multi_funnel_results.epochs(e).fitted_surface = fitted_surface;
        multi_funnel_results.epochs(e).center_lon = center_lon;
        multi_funnel_results.epochs(e).center_lat = center_lat;
        multi_funnel_results.epochs(e).center_x_idx = x0_opt;
        multi_funnel_results.epochs(e).center_y_idx = y0_opt;
        multi_funnel_results.epochs(e).max_depletion_rate = A_opt;
        multi_funnel_results.epochs(e).sigma_x_km = sig_x_km;
        multi_funnel_results.epochs(e).sigma_y_km = sig_y_km;
        multi_funnel_results.epochs(e).sigma_x_px = sig_x_px;
        multi_funnel_results.epochs(e).sigma_y_px = sig_y_px;
        multi_funnel_results.epochs(e).Z0 = Z0_opt;
        multi_funnel_results.epochs(e).volumetric_loss_km3_yr = vol_loss_km3_yr;
        multi_funnel_results.epochs(e).mean_pumping = mean_pumping_epoch;
        multi_funnel_results.epochs(e).liang_pump = mean_liang_pump;
        multi_funnel_results.epochs(e).liang_precip = mean_liang_precip;
        
        % Append to table vectors
        table_names{end+1, 1} = e_name;
        table_years{end+1, 1} = sprintf('%.0f-%.0f', floor(e_start), floor(e_end));
        table_lon(end+1, 1)   = center_lon;
        table_lat(end+1, 1)   = center_lat;
        table_A(end+1, 1)     = A_opt;
        table_sig_x(end+1, 1) = sig_x_km;
        table_sig_y(end+1, 1) = sig_y_km;
        table_vol_loss(end+1, 1) = vol_loss_km3_yr;
        table_mean_pump(end+1, 1) = mean_pumping_epoch;
        table_liang_pump(end+1, 1) = mean_liang_pump;
        table_liang_precip(end+1, 1) = mean_liang_precip;
    end
    
    %% 3. Compile & Export Multi-Epoch Metrics Table
    summary_table = table(table_names, table_years, table_lon, table_lat, table_A, ...
        table_sig_x, table_sig_y, table_vol_loss, table_mean_pump, table_liang_pump, table_liang_precip, ...
        'VariableNames', {'Epoch', 'Years', 'Epicenter_Lon_deg', 'Epicenter_Lat_deg', ...
                          'Max_Depletion_Rate_cm_yr', 'Radius_SigmaX_km', 'Radius_SigmaY_km', ...
                          'Volumetric_Loss_km3_yr', 'Mean_Pumping_m_mo', 'Liang_Pump_to_GWL', 'Liang_Precip_to_GWL'});
                      
    multi_funnel_results.summary_table = summary_table;
    
    csv_out = fullfile(tab_dir, 'multi_epoch_funnel_metrics.csv');
    writetable(summary_table, csv_out);
    fprintf('\n=== Multi-Epoch Funnel Modeling Completed! Saved: %s ===\n', csv_out);
end

%% Helper Function for Fast 1D Liang-Kleeman Information Flow
function T21 = compute_liang_1d(X1, X2)
    valid = ~isnan(X1) & ~isnan(X2);
    X1 = X1(valid); X2 = X2(valid);
    if length(X1) < 5
        T21 = NaN; return;
    end
    dX1 = diff(X1);
    X1_t = X1(1:end-1);
    X2_t = X2(1:end-1);
    C = cov(X1_t, X2_t);
    if size(C, 1) < 2 || isnan(C(1,1))
        T21 = NaN; return;
    end
    C11 = C(1,1); C12 = C(1,2); C22 = C(2,2);
    Cd_2 = cov(dX1, X2_t); C2_d1 = Cd_2(1,2);
    Cd_1 = cov(dX1, X1_t); C1_d1 = Cd_1(1,2);
    denom = (C11^2 * C22 - C11 * C12^2);
    if denom ~= 0
        T21 = (C11 * C12 * C2_d1 - C12^2 * C1_d1) / denom;
    else
        T21 = 0;
    end
end


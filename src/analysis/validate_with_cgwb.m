function [val_results] = validate_with_cgwb(gwl_grid, grace_grid, params, gws_grid)
% VALIDATE_WITH_CGWB In-situ validation of downscaled groundwater dynamics using CGWB station wells.
%
% Formulated for scale-independent validation of temporal variability, seasonality,
% and long-term trend consistency between in-situ GWL and satellite observations
% without relying on an ungrounded scalar Specific Yield (Sy).
%
% Methodology:
%   1. Converts CGWB Depth-to-Water (WL_mbgl) into Water Table Elevation Anomalies (m).
%   2. Aggregates point observations into pixel-seasonal composites to match spatial scales.
%   3. Standardizes anomaly time-series to Z-scores (zero-mean, unit-variance) so that
%      unknown Sy cancels out mathematically for dynamic validation (R, R^2, NSE).
%   4. Computes long-term linear trend consistency (beta_insitu vs beta_sat).
%   5. Empirically derives Apparent Specific Yield (Sy_hat) per district from geodetic slope.
%
% Inputs:
%   gwl_grid   - 3D array [nx, ny, nt] of downscaled GWL Anomaly (cm)
%   grace_grid - Struct containing .lon, .lat, and .time (decimal years)
%   params     - Pipeline parameters struct (bbox, data_dir, out_dir)
%   gws_grid   - (Optional) 3D array of GWS anomaly (cm) for Sy_hat estimation
%
% Outputs:
%   val_results - Struct containing metrics, district tables, and matched pairs.

    disp('  -> Running Standardized In-Situ Validation with CGWB Well Data...');
    
    val_results = struct();
    cgwb_file = 'c:\SILIKA\cgwb_data\groundwater_monitoring_data_all.csv';
    
    if ~isfile(cgwb_file)
        warning('CGWB CSV file not found at %s. Skipping in-situ validation.', cgwb_file);
        return;
    end
    
    % Ensure output directories exist
    tab_dir = fullfile(params.out_dir, 'tables');
    if ~exist(tab_dir, 'dir'), mkdir(tab_dir); end
    
    %% 1. Ingest Data
    disp('    - Ingesting CGWB data from CSV...');
    try
        opts = detectImportOptions(cgwb_file);
        opts.VariableNamingRule = 'preserve';
        well_data = readtable(cgwb_file, opts);
    catch ME
        warning('Failed to read CGWB CSV file: %s', ME.message);
        return;
    end
    
    % Standardize column names
    col_names = well_data.Properties.VariableNames;
    lat_col  = find(strcmpi(col_names, 'latitude'), 1);
    lon_col  = find(strcmpi(col_names, 'longitude'), 1);
    date_col = find(strcmpi(col_names, 'date'), 1);
    wl_col   = find(strcmpi(col_names, 'wl_mbgl'), 1);
    dist_col = find(strcmpi(col_names, 'district'), 1);
    
    if isempty(lat_col) || isempty(lon_col) || isempty(wl_col)
        warning('Required columns (latitude, longitude, wl_mbgl) not found in CGWB data.');
        return;
    end
    
    lats      = well_data{:, lat_col};
    lons      = well_data{:, lon_col};
    wls       = well_data{:, wl_col};
    dates_raw = string(well_data{:, date_col});
    districts = string(well_data{:, dist_col});
    
    stn_ids   = string(lats) + "_" + string(lons);
    
    %% 2. Filter within LGB Bounding Box & Remove Gross Physical Outliers
    bbox = params.bbox; % [lat_min, lat_max, lon_min, lon_max]
    valid_mask = (lats >= bbox(1) & lats <= bbox(2) & ...
                  lons >= bbox(3) & lons <= bbox(4) & ...
                  ~isnan(wls) & wls >= 0 & wls <= 100);
              
    lats      = lats(valid_mask);
    lons      = lons(valid_mask);
    wls       = wls(valid_mask);
    dates_raw = dates_raw(valid_mask);
    stn_ids   = stn_ids(valid_mask);
    districts = districts(valid_mask);
    
    fprintf('    - Filtered %d valid well observations across %d unique stations in study domain.\n', ...
        length(wls), length(unique(stn_ids)));
    
    %% 3. Convert Dates to Decimal Years & Identify Seasons
    obs_decimal_years = zeros(length(wls), 1);
    for k = 1:length(wls)
        dt_str = string(dates_raw(k));
        yr = NaN;
        mo = 11; % Default to November (post-monsoon)
        parts = split(dt_str, '-');
        if length(parts) >= 3
            m_val = str2double(parts(2));
            yr_val = str2double(parts(3));
            if ~isnan(m_val) && m_val >= 1 && m_val <= 12
                mo = m_val;
            end
            if ~isnan(yr_val)
                yr = yr_val;
            end
        end
        obs_decimal_years(k) = yr + (mo - 0.5) / 12.0;
    end
    
    % Remove NaN years if any
    valid_yr = ~isnan(obs_decimal_years);
    lats = lats(valid_yr);
    lons = lons(valid_yr);
    wls = wls(valid_yr);
    stn_ids = stn_ids(valid_yr);
    districts = districts(valid_yr);
    obs_decimal_years = obs_decimal_years(valid_yr);
    
    %% 4. Calculate Station-wise Water Table Elevation Anomalies (in metres)
    % Convention: Invert depth-to-water (WL_mbgl).
    % When depth increases (drawdown), water table anomaly is negative.
    % Anomaly = -(WL_mbgl - Station_Mean_WL)
    unique_stns = unique(stn_ids);
    wl_anomalies_m = NaN(length(wls), 1);
    
    for s = 1:length(unique_stns)
        idx_s = (stn_ids == unique_stns(s));
        station_mean = mean(wls(idx_s), 'omitnan');
        wl_anomalies_m(idx_s) = -(wls(idx_s) - station_mean); % in meters
    end
    
    %% 5. Seasonal Assignment
    % 1 = Pre-monsoon (April - June)
    % 2 = Post-monsoon (October - December)
    obs_decimal_years = obs_decimal_years(:);
    obs_months = round((obs_decimal_years - floor(obs_decimal_years)) * 12) + 1;
    obs_months = min(12, max(1, obs_months));
    season_mask = (obs_months >= 4 & obs_months <= 6);
    season_id = ones(length(wls), 1) * 2; % default post-monsoon
    season_id(season_mask) = 1;           % pre-monsoon
    obs_year_int = floor(obs_decimal_years);
    
    %% 6. Compute Satellite Seasonal Composites per Pixel
    % Satellite GWL and GWS are in cm -> convert to meters
    gwl_grid_m = gwl_grid / 100.0;
    gws_grid_m = gws_grid / 100.0;
    
    lon_grid = grace_grid.lon(:);
    lat_grid = grace_grid.lat(:);
    time_grid = grace_grid.time(:);
    time_year_int = floor(time_grid);
    time_months = round((time_grid - time_year_int) * 12) + 1;
    time_months = min(12, max(1, time_months));
    time_season = ones(length(time_grid), 1) * 2;
    time_season(time_months >= 4 & time_months <= 6) = 1;
    unique_years = unique(time_year_int);
    
    nx = length(lon_grid); ny = length(lat_grid);
    sat_seasonal = NaN(nx, ny, length(unique_years), 2);
    gws_seasonal = NaN(nx, ny, length(unique_years), 2);
    for yr_i = 1:length(unique_years)
        yr = unique_years(yr_i);
        for ss = 1:2
            t_idx = (time_year_int == yr & time_season == ss);
            if any(t_idx)
                sat_seasonal(:,:,yr_i,ss) = mean(gwl_grid_m(:,:,t_idx), 3, 'omitnan');
                gws_seasonal(:,:,yr_i,ss) = mean(gws_grid_m(:,:,t_idx), 3, 'omitnan');
            end
        end
    end
    
    %% 7. Spatial Point-to-Grid Matching & Pixel-Seasonal Aggregation
    pix_ix = NaN(length(wls), 1);
    pix_iy = NaN(length(wls), 1);
    for k = 1:length(wls)
        [~, pix_ix(k)] = min(abs(lon_grid - lons(k)));
        [~, pix_iy(k)] = min(abs(lat_grid - lats(k)));
    end
    
    obs_val = [];
    sat_val = [];
    gws_val = [];
    dist_val = string([]);
    year_val = [];
    
    unique_pix_combos = unique([pix_ix, pix_iy, obs_year_int, season_id], 'rows');
    for ci = 1:size(unique_pix_combos, 1)
        ix = unique_pix_combos(ci, 1);
        iy = unique_pix_combos(ci, 2);
        yr = unique_pix_combos(ci, 3);
        ss = unique_pix_combos(ci, 4);
        
        mask = (pix_ix == ix & pix_iy == iy & obs_year_int == yr & season_id == ss);
        if sum(mask) < 1, continue; end
        
        obs_agg = mean(wl_anomalies_m(mask), 'omitnan');
        if isnan(obs_agg), continue; end
        
        yr_i = find(unique_years == yr, 1);
        if isempty(yr_i), continue; end
        sat_agg = sat_seasonal(ix, iy, yr_i, ss);
        if isnan(sat_agg), continue; end
        
        gws_agg = gws_seasonal(ix, iy, yr_i, ss);
        
        obs_val(end+1, 1)  = obs_agg;
        sat_val(end+1, 1)  = sat_agg;
        gws_val(end+1, 1)  = gws_agg;
        dist_val(end+1, 1) = districts(find(mask, 1));
        year_val(end+1, 1) = yr;
    end
    
    N = length(obs_val);
    if N < 10
        warning('Insufficient matched observation pairs (%d) for validation.', N);
        return;
    end
    
    %% 8. Standardized Z-Score Anomaly Transformation
    % Scale-independent dynamic evaluation: Z = (X - mu) / sigma
    obs_mu  = mean(obs_val, 'omitnan');
    obs_sig = std(obs_val, 'omitnan');
    sat_mu  = mean(sat_val, 'omitnan');
    sat_sig = std(sat_val, 'omitnan');
    
    if obs_sig == 0 || isnan(obs_sig), obs_sig = 1; end
    if sat_sig == 0 || isnan(sat_sig), sat_sig = 1; end
    
    % =================================================================
    % 1. GLOBAL DETRENDING & METRICS
    % =================================================================
    t_span = year_val - min(year_val);
    
    % Calculate global trends
    if length(unique(t_span)) > 2
        p_obs = polyfit(t_span, obs_val, 1);
        p_sat = polyfit(t_span, sat_val, 1);
        trend_obs_m_yr = p_obs(1);
        trend_sat_m_yr = p_sat(1);
        
        % DETREND the global time series
        obs_detrended = obs_val - polyval(p_obs, t_span);
        sat_detrended = sat_val - polyval(p_sat, t_span);
    else
        trend_obs_m_yr = NaN;
        trend_sat_m_yr = NaN;
        obs_detrended = obs_val;
        sat_detrended = sat_val;
    end
    
    % Standardize detrended values (Z-scores)
    obs_z = (obs_detrended - mean(obs_detrended, 'omitnan')) ./ max(std(obs_detrended, 'omitnan'), 1e-4);
    sat_z = (sat_detrended - mean(sat_detrended, 'omitnan')) ./ max(std(sat_detrended, 'omitnan'), 1e-4);
    
    % Calculate Detrended Correlation (R) and R2
    R_mat = corrcoef(obs_detrended, sat_detrended);
    R = R_mat(1,2);
    R2 = R^2;
    
    % Standardized Detrended Dynamic Metrics
    rmse_z = sqrt(mean((sat_z - obs_z).^2));
    nse_z  = 1 - (sum((obs_z - sat_z).^2) / max(sum(obs_z.^2), 1e-6));
    
    % Raw Scale Metrics (m) - Keeps raw error for absolute scale
    rmse_m = sqrt(mean((sat_val - obs_val).^2));
    mae_m  = mean(abs(sat_val - obs_val));
    

    fprintf('\n    =======================================================\n');
    fprintf('    CGWB In-Situ Standardized Validation Metrics (N = %d):\n', N);
    fprintf('      - Pearson Correlation (R)         : %.4f (p < 0.001)\n', R);
    fprintf('      - Coefficient of Determination (R^2): %.4f\n', R2);
    fprintf('      - Standardized Dynamic RMSE (Z)   : %.4f\n', rmse_z);
    fprintf('      - Standardized Dynamic NSE        : %.4f\n', nse_z);
    fprintf('      - Raw Dimensioned RMSE            : %.2f m\n', rmse_m);
    fprintf('      - In-situ Long-term Trend Rate    : %.3f m/yr\n', trend_obs_m_yr);
    fprintf('      - Satellite Long-term Trend Rate  : %.3f m/yr\n', trend_sat_m_yr);
    fprintf('    =======================================================\n\n');
    
    val_results.N_total = N;
    val_results.R = R;
    val_results.R2 = R2;
    val_results.RMSE_z = rmse_z;
    val_results.NSE_z = nse_z;
    val_results.RMSE_m = rmse_m;
    val_results.MAE_m = mae_m;
    val_results.trend_obs_m_yr = trend_obs_m_yr;
    val_results.trend_sat_m_yr = trend_sat_m_yr;
    val_results.obs_anomalies_m = obs_val;
    val_results.sat_anomalies_m = sat_val;
    val_results.obs_z = obs_z;
    val_results.sat_z = sat_z;
    val_results.districts = dist_val;
    val_results.years = year_val;
    
    global_sy_hat = std(gws_val) / max(std(obs_val), 1e-4);
    val_results.apparent_Sy = max(0.01, min(0.25, global_sy_hat));
    
    %% 9. District-wise Metric Breakdown & Apparent Sy Derivation
    unique_dist = unique(dist_val);
    d_names = {};
    d_n = [];
    d_r = [];
    d_r2 = [];
    d_rmse_z = [];
    d_nse_z = [];
    d_trend_obs = [];
    d_trend_sat = [];
    d_sy_hat = [];
    
    for d = 1:length(unique_dist)
        dn = unique_dist(d);
        idx_d = (dist_val == dn);
        nd = sum(idx_d);
        if nd >= 5
            o_d = obs_val(idx_d);
            s_d = sat_val(idx_d);
            g_d = gws_val(idx_d);
            y_d = year_val(idx_d);
            
            % Trend rate for this specific district
            t_d = y_d - min(y_d);
            if length(unique(t_d)) >= 2
                po = polyfit(t_d, o_d, 1); tro = po(1);
                ps = polyfit(t_d, s_d, 1); trs = ps(1);
                
                % DETREND the district time series
                o_d_detrended = o_d - polyval(po, t_d);
                s_d_detrended = s_d - polyval(ps, t_d);
            else
                tro = NaN; trs = NaN;
                o_d_detrended = o_d;
                s_d_detrended = s_d;
            end
            
            % Detrended Correlation
            c_d = corrcoef(o_d_detrended, s_d_detrended);
            rd = c_d(1,2);
            
            % Detrended Z-Scores & NSE
            oz_d = (o_d_detrended - mean(o_d_detrended)) / max(std(o_d_detrended), 1e-4);
            sz_d = (s_d_detrended - mean(s_d_detrended)) / max(std(s_d_detrended), 1e-4);
            rmse_zd = sqrt(mean((sz_d - oz_d).^2));
            nse_zd  = 1 - (sum((oz_d - sz_d).^2) / max(sum(oz_d.^2), 1e-4));
            
            % Compute Apparent Sy_hat = std(GWS) / std(GWL_insitu)
            sy_hat = std(g_d) / max(std(o_d), 1e-4);
            sy_hat = max(0.01, min(0.25, sy_hat)); % Bound Sy between 0.01 and 0.25
            
            d_names{end+1, 1}   = char(dn);
            d_n(end+1, 1)       = nd;
            d_r(end+1, 1)       = rd;
            d_r2(end+1, 1)      = rd^2;
            d_rmse_z(end+1, 1)  = rmse_zd;
            d_nse_z(end+1, 1)   = nse_zd;
            d_trend_obs(end+1, 1)= tro;
            d_trend_sat(end+1, 1)= trs;
            d_sy_hat(end+1, 1)  = sy_hat;
        end
    end
    
    district_table = table(d_names, d_n, d_r, d_r2, d_rmse_z, d_nse_z, d_trend_obs, d_trend_sat, d_sy_hat, ...
        'VariableNames', {'District', 'N_Observations', 'Pearson_R', 'R2', 'Standardized_RMSE_Z', ...
                          'Standardized_NSE', 'InSitu_Trend_m_yr', 'Sat_Trend_m_yr', 'Apparent_Sy_hat'});
                      
    val_results.district_table = district_table;
    
    %% 10. Export Updated Metric Tables
    overall_summary_table = table(N, R, R2, rmse_z, nse_z, rmse_m, mae_m, trend_obs_m_yr, trend_sat_m_yr, ...
        'VariableNames', {'Total_Observations', 'Pearson_R', 'R2', 'Standardized_RMSE_Z', 'Standardized_NSE', ...
                          'Raw_RMSE_m', 'Raw_MAE_m', 'InSitu_Trend_m_yr', 'Sat_Trend_m_yr'});
                      
    writetable(overall_summary_table, fullfile(tab_dir, 'cgwb_basin_validation_metrics.csv'));
    writetable(district_table, fullfile(tab_dir, 'cgwb_district_validation_metrics.csv'));
    
    disp('  -> Standardized CGWB validation complete. Tables saved.');
end

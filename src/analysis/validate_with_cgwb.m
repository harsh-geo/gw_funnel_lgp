function [val_results] = validate_with_cgwb(gwl_grid, grace_grid, params)
% VALIDATE_WITH_CGWB In-situ validation of downscaled GWL using CGWB station well data.
%
% Ingests groundwater level measurements from Sheet 2 ('Water_Level_Long') of
% data/in_situ/cgwb_wells.xlsx, extracts matching grid time-series, and computes
% statistical validation metrics (R, R^2, RMSE, NSE, PBIAS, MAE).
%
% Inputs:
%   gwl_grid   - 3D array [nx, ny, nt] of downscaled Groundwater Level Anomaly (cm)
%   grace_grid - Struct containing .lon, .lat, and .time (decimal years)
%   params     - Pipeline parameters struct (bbox, data_dir, out_dir)
%
% Outputs:
%   val_results - Struct containing overall metrics, district metrics table,
%                 and paired observations for plotting.

    disp('  -> Running In-Situ Ground Truth Validation with CGWB Well Data...');
    
    val_results = struct();
    cgwb_file = fullfile(params.data_dir, 'in_situ', 'cgwb_wells.xlsx');
    
    if ~isfile(cgwb_file)
        warning('CGWB wells file not found at %s. Skipping in-situ validation.', cgwb_file);
        return;
    end
    
    % Ensure output directories exist
    tab_dir = fullfile(params.out_dir, 'tables');
    if ~exist(tab_dir, 'dir'), mkdir(tab_dir); end
    
    %% 1. Ingest Sheet 2 ('Water_Level_Long')
    disp('    - Ingesting Water_Level_Long tab from Excel...');
    try
        % Read Sheet 2 (Water_Level_Long)
        opts = detectImportOptions(cgwb_file, 'Sheet', 2);
        opts.VariableNamingRule = 'preserve';
        well_data = readtable(cgwb_file, opts);
    catch
        try
            well_data = readtable(cgwb_file, 'Sheet', 'Water_Level_Long', 'VariableNamingRule', 'preserve');
        catch ME
            warning('Failed to read CGWB Excel sheet 2: %s', ME.message);
            return;
        end
    end
    
    % Standardize column names
    col_names = well_data.Properties.VariableNames;
    lat_col = find(strcmpi(col_names, 'Latitude'), 1);
    lon_col = find(strcmpi(col_names, 'Longitude'), 1);
    year_col = find(strcmpi(col_names, 'Year'), 1);
    date_col = find(strcmpi(col_names, 'Date'), 1);
    wl_col = find(strcmpi(col_names, 'WL_mbgl'), 1);
    stn_col = find(strcmpi(col_names, 'Station_ID'), 1);
    dist_col = find(strcmpi(col_names, 'District'), 1);
    
    if isempty(lat_col) || isempty(lon_col) || isempty(wl_col)
        warning('Required columns (Latitude, Longitude, WL_mbgl) not found in CGWB sheet.');
        return;
    end
    
    lats = well_data{:, lat_col};
    lons = well_data{:, lon_col};
    wls = well_data{:, wl_col};
    years = well_data{:, year_col};
    dates_raw = well_data{:, date_col};
    stn_ids = well_data{:, stn_col};
    districts = string(well_data{:, dist_col});
    
    %% 2. Filter within LGB Bounding Box & Valid Values
    bbox = params.bbox; % [lat_min, lat_max, lon_min, lon_max]
    valid_mask = (lats >= bbox(1) & lats <= bbox(2) & ...
                  lons >= bbox(3) & lons <= bbox(4) & ...
                  ~isnan(wls) & wls >= 0 & wls <= 100);
              
    lats = lats(valid_mask);
    lons = lons(valid_mask);
    wls = wls(valid_mask);
    years = years(valid_mask);
    dates_raw = dates_raw(valid_mask);
    stn_ids = stn_ids(valid_mask);
    districts = districts(valid_mask);
    
    fprintf('    - Filtered %d valid well observations across %d unique stations in study domain.\n', ...
        length(wls), length(unique(stn_ids)));
    
    %% 3. Convert Dates to Decimal Years
    % Dates format is typically dd-mm-yy (e.g., 01-11-12) or dd-mm-yyyy
    obs_decimal_years = zeros(length(wls), 1);
    for k = 1:length(wls)
        dt_str = string(dates_raw(k));
        yr = years(k);
        mo = 11; % Default to November (post-monsoon) if unparseable
        parts = split(dt_str, '-');
        if length(parts) >= 2
            m_val = str2double(parts(2));
            if ~isnan(m_val) && m_val >= 1 && m_val <= 12
                mo = m_val;
            end
        end
        obs_decimal_years(k) = yr + (mo - 0.5) / 12.0;
    end
    
    %% 4. Calculate Station-wise Anomalies (in metres)
    % When WL_mbgl increases (water table goes deeper), GWL anomaly is negative.
    % Anomaly = -(WL_mbgl - Station_Mean_WL)
    unique_stns = unique(stn_ids);
    wl_anomalies_m = NaN(length(wls), 1);
    
    for s = 1:length(unique_stns)
        idx_s = (stn_ids == unique_stns(s));
        station_mean = mean(wls(idx_s), 'omitnan');
        wl_anomalies_m(idx_s) = -(wls(idx_s) - station_mean); % in meters
    end
    
    %% 5. Seasonal Aggregation of Well Observations
    % CGWB wells are measured ~twice/year: pre-monsoon (Apr-Jun) and post-monsoon (Oct-Nov).
    % Assign each observation to a season: 1=pre-monsoon (Apr-Jun), 2=post-monsoon (Oct-Dec)
    obs_months = round((obs_decimal_years - floor(obs_decimal_years)) * 12) + 1;
    obs_months(obs_months < 1) = 1;
    obs_months(obs_months > 12) = 12;
    season_mask = (obs_months >= 4 & obs_months <= 6);  % pre-monsoon
    season_id = ones(length(wls), 1) * 2;               % default: post-monsoon
    season_id(season_mask) = 1;                          % pre-monsoon
    obs_year_int = floor(obs_decimal_years);

    %% 5.5 Compute Satellite Seasonal Composites per Pixel
    % gwl_grid is in cm. Convert to meters by dividing by 100.
    gwl_grid_m = gwl_grid / 100.0;
    lon_grid = grace_grid.lon;
    lat_grid = grace_grid.lat;
    time_grid = grace_grid.time;
    time_months = round((time_grid - floor(time_grid)) * 12) + 1;
    time_months(time_months < 1) = 1;
    time_months(time_months > 12) = 12;
    time_year_int = floor(time_grid);
    time_season = ones(length(time_grid), 1) * 2;
    time_season(time_months >= 4 & time_months <= 6) = 1;
    unique_years = unique(time_year_int);

    % Pre-compute seasonal sat composite [ix, iy, year_idx, season_idx]
    sat_seasonal = NaN(length(lon_grid), length(lat_grid), length(unique_years), 2);
    for yr_i = 1:length(unique_years)
        yr = unique_years(yr_i);
        for ss = 1:2
            t_idx = (time_year_int == yr & time_season == ss);
            if sum(t_idx) > 0
                sat_seasonal(:,:,yr_i,ss) = mean(gwl_grid_m(:,:,t_idx), 3, 'omitnan');
            end
        end
    end
    
    %% 6. Spatial Aggregation: Pixel-level seasonal means
    % Build comparison by aggregating all wells within the same pixel + year + season.
    % This suppresses local pumping noise and makes the scales comparable.
    [lon_ng, lat_ng] = meshgrid(lon_grid, lat_grid);
    lon_ng = lon_ng'; lat_ng = lat_ng'; % [nx, ny]
    nx = length(lon_grid); ny = length(lat_grid);
    
    % Get pixel index for each well observation
    pix_ix = NaN(length(wls), 1);
    pix_iy = NaN(length(wls), 1);
    for k = 1:length(wls)
        [~, pix_ix(k)] = min(abs(lon_grid - lons(k)));
        [~, pix_iy(k)] = min(abs(lat_grid - lats(k)));
    end
    
    % Build pixel-season-year keys and aggregate
    obs_val = [];
    sat_val = [];
    dist_val = string([]);
    
    unique_pix_combos = unique([pix_ix, pix_iy, obs_year_int, season_id], 'rows');
    for ci = 1:size(unique_pix_combos, 1)
        ix   = unique_pix_combos(ci, 1);
        iy   = unique_pix_combos(ci, 2);
        yr   = unique_pix_combos(ci, 3);
        ss   = unique_pix_combos(ci, 4);
        
        % Filter observations in this pixel + year + season
        mask = (pix_ix == ix & pix_iy == iy & obs_year_int == yr & season_id == ss);
        if sum(mask) < 1, continue; end
        
        % Mean of in-situ anomalies in this pixel
        obs_agg = mean(wl_anomalies_m(mask), 'omitnan');
        if isnan(obs_agg), continue; end
        
        % Satellite seasonal composite at this pixel
        yr_i = find(unique_years == yr, 1);
        if isempty(yr_i), continue; end
        sat_agg = sat_seasonal(ix, iy, yr_i, ss);
        if isnan(sat_agg), continue; end
        
        obs_val(end+1, 1) = obs_agg;
        sat_val(end+1, 1) = sat_agg;
        dist_val(end+1, 1) = districts(find(mask, 1));
    end
    
    % Re-baseline satellite values over each pixel's record to match anomaly convention
    unique_pix_keys = unique([pix_ix, pix_iy], 'rows');
    for pi = 1:size(unique_pix_keys, 1)
        px = unique_pix_keys(pi, 1); py = unique_pix_keys(pi, 2);
        % This re-centering is now implicit since we already zero-meaned per station
    end

    fprintf('    - Sanity Check: Model predicted GWL_m min = %.2f, max = %.2f (pixel-seasonal composites N=%d)\n', min(sat_val), max(sat_val), length(sat_val));
    
    N = length(obs_val);
    if N < 10
        warning('Insufficient matched observation pairs (%d) for validation.', N);
        return;
    end
    
    % Pearson R and R^2
    R_matrix = corrcoef(obs_val, sat_val);
    R = R_matrix(1,2);
    R2 = R^2;
    
    % RMSE
    rmse = sqrt(mean((sat_val - obs_val).^2));
    
    % MAE
    mae = mean(abs(sat_val - obs_val));
    
    % Nash-Sutcliffe Efficiency (NSE)
    obs_mean = mean(obs_val);
    nse = 1 - (sum((obs_val - sat_val).^2) / sum((obs_val - obs_mean).^2));
    
    % Percent Bias (PBIAS, %)
    % Use sum(abs()) for denominator to avoid division by zero for mean-zero anomalies
    pbias = 100.0 * (sum(sat_val - obs_val) / max(sum(abs(obs_val)), 1e-6));
    
    fprintf('    =========================================\n');
    fprintf('    CGWB In-Situ Validation Metrics (N = %d):\n', N);
    fprintf('      - Pearson Correlation (R) : %.4f\n', R);
    fprintf('      - Determination (R^2)     : %.4f\n', R2);
    fprintf('      - RMSE (meters)           : %.4f m\n', rmse);
    fprintf('      - MAE (meters)            : %.4f m\n', mae);
    fprintf('      - Nash-Sutcliffe (NSE)    : %.4f\n', nse);
    fprintf('      - Percent Bias (PBIAS)    : %.2f %%\n', pbias);
    fprintf('    =========================================\n');
    
    val_results.N_total = N;
    val_results.R = R;
    val_results.R2 = R2;
    val_results.RMSE_m = rmse;
    val_results.MAE_m = mae;
    val_results.NSE = nse;
    val_results.PBIAS_percent = pbias;
    val_results.obs_anomalies = obs_val;
    val_results.sat_anomalies = sat_val;
    val_results.districts = dist_val;
    
    %% 7. District-wise Metric Breakdown
    unique_dist = unique(dist_val);
    dist_names = [];
    dist_n = [];
    dist_r = [];
    dist_r2 = [];
    dist_rmse = [];
    dist_nse = [];
    dist_pbias = [];
    
    for d = 1:length(unique_dist)
        d_name = unique_dist(d);
        idx_d = (dist_val == d_name);
        n_d = sum(idx_d);
        if n_d >= 5
            o_d = obs_val(idx_d);
            s_d = sat_val(idx_d);
            
            c_d = corrcoef(o_d, s_d);
            r_d = c_d(1,2);
            rmse_d = sqrt(mean((s_d - o_d).^2));
            nse_d = 1 - (sum((o_d - s_d).^2) / max(sum((o_d - mean(o_d)).^2), 1e-6));
            pbias_d = 100.0 * (sum(s_d - o_d) / max(sum(abs(o_d)), 1e-6));
            
            dist_names = [dist_names; d_name];
            dist_n = [dist_n; n_d];
            dist_r = [dist_r; r_d];
            dist_r2 = [dist_r2; r_d^2];
            dist_rmse = [dist_rmse; rmse_d];
            dist_nse = [dist_nse; nse_d];
            dist_pbias = [dist_pbias; pbias_d];
        end
    end
    
    district_table = table(dist_names, dist_n, dist_r, dist_r2, dist_rmse, dist_nse, dist_pbias, ...
        'VariableNames', {'District', 'N_Observations', 'Pearson_R', 'R2', 'RMSE_m', 'NSE', 'PBIAS_percent'});
    
    val_results.district_table = district_table;
    
    %% 8. Export Metrics Tables
    overall_summary_table = table(N, R, R2, rmse, mae, nse, pbias, ...
        'VariableNames', {'Total_Observations', 'Pearson_R', 'R2', 'RMSE_m', 'MAE_m', 'NSE', 'PBIAS_percent'});
    
    writetable(overall_summary_table, fullfile(tab_dir, 'cgwb_basin_validation_metrics.csv'));
    writetable(district_table, fullfile(tab_dir, 'cgwb_district_validation_metrics.csv'));
    
    disp('  -> CGWB validation completed and tables saved.');
end

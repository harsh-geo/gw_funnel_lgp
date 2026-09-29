function sy_map = estimate_specific_yield(gws_grid, grace_grid, params)
% ESTIMATE_SPECIFIC_YIELD Empirically derives Apparent Specific Yield (Sy) map
% by comparing Satellite GWS anomalies with CGWB in-situ GWL anomalies.
%
% Sy = std(GWS) / std(GWL_insitu) calculated per district and then interpolated.

    disp('  -> Estimating Spatially Distributed Specific Yield (Sy)...');
    
    cgwb_file = 'c:\SILIKA\cgwb_data\groundwater_monitoring_data_all.csv';
    [w, h, ~] = size(gws_grid); % In main_pipeline, they use [nx, ny, nt] or [h, w, ~]. Wait, let's use size(gws_grid, 1), size(gws_grid, 2).
    nx = size(gws_grid, 1);
    ny = size(gws_grid, 2);
    sy_map = ones(nx, ny) * 0.12; % Fallback base map
    
    if ~isfile(cgwb_file)
        warning('CGWB CSV file not found at %s. Using default Sy = 0.12.', cgwb_file);
        return;
    end
    
    try
        opts = detectImportOptions(cgwb_file);
        opts.VariableNamingRule = 'preserve';
        well_data = readtable(cgwb_file, opts);
    catch ME
        warning('Failed to read CGWB CSV file: %s. Using default Sy = 0.12.', ME.message);
        return;
    end
    
    col_names = well_data.Properties.VariableNames;
    lat_col  = find(strcmpi(col_names, 'latitude'), 1);
    lon_col  = find(strcmpi(col_names, 'longitude'), 1);
    date_col = find(strcmpi(col_names, 'date'), 1);
    wl_col   = find(strcmpi(col_names, 'wl_mbgl'), 1);
    dist_col = find(strcmpi(col_names, 'district'), 1);
    
    if isempty(lat_col) || isempty(lon_col) || isempty(wl_col)
        warning('Required columns not found in CGWB data. Using default Sy = 0.12.');
        return;
    end
    
    lats      = well_data{:, lat_col};
    lons      = well_data{:, lon_col};
    wls       = well_data{:, wl_col};
    dates_raw = string(well_data{:, date_col});
    districts = string(well_data{:, dist_col});
    
    stn_ids   = string(lats) + "_" + string(lons);
    
    bbox = params.bbox;
    valid_mask = (lats >= bbox(1) & lats <= bbox(2) & ...
                  lons >= bbox(3) & lons <= bbox(4) & ...
                  ~isnan(wls) & wls >= 0 & wls <= 100);
              
    lats      = lats(valid_mask);
    lons      = lons(valid_mask);
    wls       = wls(valid_mask);
    dates_raw = dates_raw(valid_mask);
    stn_ids   = stn_ids(valid_mask);
    districts = districts(valid_mask);
    
    obs_decimal_years = zeros(length(wls), 1);
    for k = 1:length(wls)
        dt_str = string(dates_raw(k));
        yr = NaN;
        mo = 11;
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
    
    valid_yr = ~isnan(obs_decimal_years);
    lats = lats(valid_yr);
    lons = lons(valid_yr);
    wls = wls(valid_yr);
    stn_ids = stn_ids(valid_yr);
    districts = districts(valid_yr);
    obs_decimal_years = obs_decimal_years(valid_yr);
    
    unique_stns = unique(stn_ids);
    wl_anomalies_m = NaN(length(wls), 1);
    
    for s = 1:length(unique_stns)
        idx_s = (stn_ids == unique_stns(s));
        station_mean = mean(wls(idx_s), 'omitnan');
        wl_anomalies_m(idx_s) = -(wls(idx_s) - station_mean);
    end
    
    obs_months = round((obs_decimal_years - floor(obs_decimal_years)) * 12) + 1;
    obs_months = min(12, max(1, obs_months));
    season_mask = (obs_months >= 4 & obs_months <= 6);
    season_id = ones(length(wls), 1) * 2;
    season_id(season_mask) = 1;
    obs_year_int = floor(obs_decimal_years);
    
    gws_m = gws_grid / 100.0;
    
    lon_grid = grace_grid.lon(:);
    lat_grid = grace_grid.lat(:);
    time_grid = grace_grid.time(:);
    time_year_int = floor(time_grid);
    time_months = round((time_grid - time_year_int) * 12) + 1;
    time_months = min(12, max(1, time_months));
    time_season = ones(length(time_grid), 1) * 2;
    time_season(time_months >= 4 & time_months <= 6) = 1;
    unique_years = unique(time_year_int);
    
    sat_seasonal = NaN(nx, ny, length(unique_years), 2);
    for yr_i = 1:length(unique_years)
        yr = unique_years(yr_i);
        for ss = 1:2
            t_idx = (time_year_int == yr & time_season == ss);
            if any(t_idx)
                sat_seasonal(:,:,yr_i,ss) = mean(gws_m(:,:,t_idx), 3, 'omitnan');
            end
        end
    end
    
    pix_ix = NaN(length(wls), 1);
    pix_iy = NaN(length(wls), 1);
    for k = 1:length(wls)
        [~, pix_ix(k)] = min(abs(lon_grid - lons(k)));
        [~, pix_iy(k)] = min(abs(lat_grid - lats(k)));
    end
    
    obs_val = [];
    sat_val = [];
    dist_val = string([]);
    stn_lon_val = [];
    stn_lat_val = [];
    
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
        
        obs_val(end+1, 1)  = obs_agg;
        sat_val(end+1, 1)  = sat_agg;
        dist_val(end+1, 1) = districts(find(mask, 1));
        
        stn_lon_val(end+1, 1) = lon_grid(ix);
        stn_lat_val(end+1, 1) = lat_grid(iy);
    end
    
    unique_dist = unique(dist_val);
    sy_dict = dictionary(string([]), double([]));
    
    for d = 1:length(unique_dist)
        dn = unique_dist(d);
        idx_d = (dist_val == dn);
        nd = sum(idx_d);
        if nd >= 5
            o_d = obs_val(idx_d);
            s_d = sat_val(idx_d);
            
            % Sy_hat = std(GWS) / std(GWL)
            sy_hat_d = max(0.01, min(0.25, std(s_d) / max(std(o_d), 1e-4)));
            sy_dict(dn) = sy_hat_d;
        end
    end
    
    pts_lon = [];
    pts_lat = [];
    pts_sy  = [];
    
    for i = 1:length(dist_val)
        dn = dist_val(i);
        if isKey(sy_dict, dn)
            pts_lon(end+1, 1) = stn_lon_val(i);
            pts_lat(end+1, 1) = stn_lat_val(i);
            pts_sy(end+1, 1)  = sy_dict(dn);
        end
    end
    
    if length(unique(pts_sy)) > 1
        % NOTE: lon_grid is typically [nx,1] and lat_grid is [ny,1].
        % When using meshgrid, we need [LatGrid, LonGrid] or [LonGrid, LatGrid]
        % It depends on how gwl_grid is sized. Usually nx = lon, ny = lat.
        % So [LonGrid, LatGrid] = ndgrid(lon_grid, lat_grid) is better to match [nx, ny]
        [LonGrid, LatGrid] = ndgrid(lon_grid, lat_grid);
        
        sy_map_interp = griddata(pts_lon, pts_lat, pts_sy, LonGrid, LatGrid, 'natural');
        sy_map_nearest = griddata(pts_lon, pts_lat, pts_sy, LonGrid, LatGrid, 'nearest');
        
        nan_mask = isnan(sy_map_interp);
        sy_map_interp(nan_mask) = sy_map_nearest(nan_mask);
        
        if any(isnan(sy_map_interp(:)))
            mean_sy = mean(pts_sy, 'omitnan');
            if isnan(mean_sy), mean_sy = 0.12; end
            sy_map_interp(isnan(sy_map_interp)) = mean_sy;
        end
        
        sy_map = sy_map_interp;
        disp('  -> Spatially distributed Sy map successfully generated.');
    else
        mean_sy = 0.12;
        if ~isempty(pts_sy)
            mean_sy = mean(pts_sy, 'omitnan');
        end
        disp(['  -> Insufficient spatial variance in Sy. Using constant Sy = ' num2str(mean_sy)]);
        sy_map = ones(nx, ny) * mean_sy;
    end
    
    sy_map = imgaussfilt(sy_map, 2);
end

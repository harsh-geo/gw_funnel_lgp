function [grace_processed, gldas_processed] = ingest_and_regrid(grace_file, grace_dates_file, gldas_file, params)
% INGEST_AND_REGRID Reads, crops, regrids, and aligns GRACE and GLDAS data.
%
% Inputs:
%   grace_file - Path to raw GRACE NetCDF file (e.g., grace_corrected_monthly.nc)
%   grace_dates_file - Path to MAT file with GRACE dates (e.g., grace_dates.mat)
%   gldas_file - Path to raw GLDAS/ERA5 NetCDF file
%   params     - Struct containing bounding box, target resolution, and baseline
%
% Outputs:
%   grace_processed - Struct with regridded and baseline-adjusted TWSA
%   gldas_processed - Struct with regridded hydrological variables (SM, CW, SWE)

    disp('  -> Loading raw NetCDF files...');
    
    if ~isfile(grace_file) || ~isfile(gldas_file)
        error('Input files not found. Please place data in data/raw/');
    end
    
    % Target Grid Definition
    lat_target = params.bbox(1) : params.target_res : params.bbox(2);
    lon_target = params.bbox(3) : params.target_res : params.bbox(4);
    [LonT, LatT] = ndgrid(lon_target, lat_target);
    
    %% Process GRACE Data
    disp('  -> Processing GRACE data (creating continuous timeline)...');
    
    % Read and align GRACE to a strictly continuous monthly timeline
    try
        [twsa_raw, time_g, lat_g, lon_g] = create_continuous_grace(grace_file, grace_dates_file);
    catch ME
        error('Failed to read and align GRACE data. %s', ME.message);
    end
    
    % Regrid GRACE to target resolution (both smooth interpolated and native coarse blocky)
    [LonG, LatG] = ndgrid(lon_g, lat_g);
    n_time_g = length(time_g);
    twsa_target = NaN(length(lon_target), length(lat_target), n_time_g);
    twsa_coarse_blocky = NaN(length(lon_target), length(lat_target), n_time_g);
    
    for t = 1:n_time_g
        % Extract single time slice
        slice = double(twsa_raw(:,:,t));
        
        % If slice is entirely NaN, keep target as NaN
        if all(isnan(slice), 'all')
            twsa_target(:,:,t) = NaN;
            twsa_coarse_blocky(:,:,t) = NaN;
        else
            % Smooth interpolation for continuous processing
            F_linear = griddedInterpolant(LonG, LatG, slice, 'linear', 'none');
            twsa_target(:,:,t) = F_linear(LonT, LatT);
            
            % Native blocky footprint (nearest-neighbor) to preserve authentic coarse scale
            F_nearest = griddedInterpolant(LonG, LatG, slice, 'nearest', 'none');
            twsa_coarse_blocky(:,:,t) = F_nearest(LonT, LatT);
        end
    end
    
    %% Process GLDAS Data
    disp('  -> Processing GLDAS data...');
    % Read metadata and variables
    try
        lat_gl = ncread(gldas_file, 'lat');
        lon_gl = ncread(gldas_file, 'lon');
        time_raw_gl = ncread(gldas_file, 'time');
        soil_moisture = ncread(gldas_file, 'SoilMoi0_10cm_inst') + ...
                        ncread(gldas_file, 'SoilMoi10_40cm_inst') + ...
                        ncread(gldas_file, 'SoilMoi40_100cm_inst') + ...
                        ncread(gldas_file, 'SoilMoi100_200cm_inst'); % kg/m^2 = mm
        canopy_water = ncread(gldas_file, 'CanopInt_inst');
        snow_water = ncread(gldas_file, 'SWE_inst');
    catch
        error('Failed to read GLDAS variables. Check variable names.');
    end
    
    % Convert GLDAS units from mm to cm EWH to match GRACE
    total_water_gl = (soil_moisture + canopy_water + snow_water) / 10.0;
    
    % Convert GLDAS time to decimal years (days since 2000-01-01)
    epoch_gl = datetime(2000, 1, 1);
    time_dates_gl = epoch_gl + days(time_raw_gl);
    time_gl = year(time_dates_gl) + (month(time_dates_gl) - 0.5) / 12;
    time_gl = time_gl(:);
    
    % Regrid GLDAS to target resolution
    [LonGL, LatGL] = ndgrid(lon_gl, lat_gl);
    n_time_gl = length(time_gl);
    gldas_target = NaN(length(lon_target), length(lat_target), n_time_gl);
    
    for t = 1:n_time_gl
        slice = double(total_water_gl(:,:,t));
        F = griddedInterpolant(LonGL, LatGL, slice, 'linear', 'none');
        gldas_target(:,:,t) = F(LonT, LatT);
    end
    
    %% Time Alignment between GRACE and GLDAS
    disp('  -> Aligning GRACE and GLDAS timelines...');
    [~, idx_g_common, idx_gl_common] = intersect(round(time_g, 3), round(time_gl, 3));
    
    if isempty(idx_g_common)
        warning('No overlapping time periods found between GRACE and GLDAS.');
    end
    
    time_common = time_g(idx_g_common);
    twsa_target = twsa_target(:,:,idx_g_common);
    twsa_coarse_blocky = twsa_coarse_blocky(:,:,idx_g_common);
    gldas_target = gldas_target(:,:,idx_gl_common);
    
    %% Baseline Alignment (2004.0 - 2009.999)
    disp('  -> Performing baseline alignment (2004-2009)...');
    
    % Find indices for baseline period using the common timeline
    idx_base = find(time_common >= params.baseline_period(1) & time_common < params.baseline_period(2));
    
    if isempty(idx_base)
        warning('Baseline period not found in time array. Skipping baseline alignment.');
    else
        % Calculate temporal mean over baseline period
        baseline_g = mean(twsa_target(:,:,idx_base), 3, 'omitnan');
        baseline_gl = mean(gldas_target(:,:,idx_base), 3, 'omitnan');
        
        % Subtract baseline to create anomalies
        twsa_target = twsa_target - baseline_g;
        twsa_coarse_blocky = twsa_coarse_blocky - baseline_g;
        gldas_target = gldas_target - baseline_gl;
    end
    
    %% Package Outputs
    grace_processed.lon = lon_target;
    grace_processed.lat = lat_target;
    grace_processed.time = time_common;
    grace_processed.twsa = twsa_target;
    grace_processed.twsa_coarse_blocky = twsa_coarse_blocky;
    grace_processed.lon_raw = lon_g;
    grace_processed.lat_raw = lat_g;
    
    gldas_processed.lon = lon_target;
    gldas_processed.lat = lat_target;
    gldas_processed.time = time_common;
    gldas_processed.total_water = gldas_target; % EWH in cm
    
    disp('  -> Preprocessing complete.');
end

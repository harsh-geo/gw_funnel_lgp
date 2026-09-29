% main_pipeline.m
% Master orchestrator for the GRACE downscaling and hydro-causal modeling pipeline
% Target: Lower Ganga Basin (LGB), West Bengal
% Bounding Box: 21.5°N to 27.5°N, 85.5°E to 89.9°E
% Target Resolution: 0.0625 degrees (~5km)

clc; clear; close all;

%% 1. Global Parameters & Project Setup
disp('--- Starting LGB GRACE Downscaling Pipeline ---');

params.bbox = [21.5, 27.5, 85.5, 89.9]; % [lat_min, lat_max, lon_min, lon_max]
params.target_res = 0.0625;
params.baseline_period = [2004.0, 2009.999]; % In decimal years
params.python_cmd = 'C:\Users\harsh\miniconda3\python.exe'; % Path to Python executable
params.data_dir = fullfile(pwd, 'data');
params.out_dir = fullfile(pwd, 'outputs');

% Ensure paths are set
if ~exist(params.data_dir, 'dir')
    setup_project_directories();
end
addpath(genpath('src'));

%% 2. Module 1: Preprocessing & Data Ingestion
disp('Running Module 1: Preprocessing...');
% Note: In actual execution, paths to NetCDF files would be provided here.
grace_raw_file = fullfile(params.data_dir, 'raw', 'grace_corrected_monthly.nc');
grace_dates_file = fullfile(params.data_dir, 'raw', 'grace_dates.mat');
gldas_raw_file = fullfile(params.data_dir, 'raw', 'gldas_noah.nc');

% Ingest and regrid GRACE and GLDAS data
try
    [grace_grid, gldas_grid] = ingest_and_regrid(grace_raw_file, grace_dates_file, gldas_raw_file, params);
    disp('Preprocessing completed successfully.');
catch ME
    error('Preprocessing failed: %s\nEnsure raw NetCDF files are placed in data/raw/ and correctly named.', ME.message);
end

%% 2.5. Module 1.5: Missing Data Imputation (EOF)
disp('Running Module 1.5: Missing Data Imputation...');
num_eofs = 10; % You can tune this hyperparameter based on variance explained
grace_grid = impute_grace_gaps_eof(grace_grid, num_eofs);

%% 2.75 Module 1.75: Load Auxiliary Features for Downscaling (MODIS NDVI)
disp('Running Module 1.75: Loading Auxiliary Features (MODIS NDVI)...');
modis_raw_file = fullfile(params.data_dir, 'raw', 'modis_ndvi.nc');
if exist(modis_raw_file, 'file')
    disp('  -> Found MODIS NDVI data. Loading and regridding...');
    try
        info = ncinfo(modis_raw_file);
        var_name = info.Variables(end).Name; % Typically the last variable contains the data
        ndvi_raw = double(ncread(modis_raw_file, var_name));
        
        [nx, ny, nt] = size(grace_grid.twsa);
        if ndims(ndvi_raw) <= 2
            ndvi_2d = imresize(ndvi_raw, [nx, ny]);
            ndvi_data = repmat(ndvi_2d, [1, 1, nt]);
        else
            if size(ndvi_raw, 3) == nt
                ndvi_data = imresize3(ndvi_raw, [nx, ny, nt]);
            else
                n_slices = size(ndvi_raw, 3);
                ndvi_spat = zeros(nx, ny, n_slices);
                for s_i = 1:n_slices
                    ndvi_spat(:,:,s_i) = imresize(ndvi_raw(:,:,s_i), [nx, ny]);
                end
                if n_slices == 1
                    ndvi_data = repmat(ndvi_spat, [1, 1, nt]);
                else
                    ndvi_data = imresize3(ndvi_spat, [nx, ny, nt]);
                end
            end
        end
        
        % Apply MODIS scale factor (0.0001) if values exceed [-1, 1] range
        if max(abs(ndvi_data(:))) > 2.0
            ndvi_data = ndvi_data * 0.0001;
        end
    catch ME
        warning('Failed to load MODIS NDVI: %s', ME.message);
        ndvi_data = [];
    end
else
    disp('  -> MODIS NDVI data not found. To include it, run download_modis.py and process_modis.sh');
    ndvi_data = [];
end

%% 2.85 Module 1.85: Load Auxiliary Features for Downscaling (SRTM DEM)
disp('Running Module 1.85: Loading Static Auxiliary Features (SRTM)...');
srtm_elev_file = fullfile(params.data_dir, 'raw', 'srtm_elevation.nc');
srtm_slope_file = fullfile(params.data_dir, 'raw', 'srtm_slope.nc');

if exist(srtm_elev_file, 'file') && exist(srtm_slope_file, 'file')
    disp('  -> Found SRTM data. Loading static elevation and slope...');
    try
        elev_raw = double(ncread(srtm_elev_file, 'Band1'));
        slope_raw = double(ncread(srtm_slope_file, 'Band1'));
        
        [nx, ny, nt] = size(grace_grid.twsa);
        % Resize 2D static spatial grid to target [nx, ny] then replicate across time
        elev_2d = imresize(elev_raw, [nx, ny]);
        slope_2d = imresize(slope_raw, [nx, ny]);
        
        elev_data = repmat(elev_2d, [1, 1, nt]);
        slope_data = repmat(slope_2d, [1, 1, nt]);
    catch ME
        warning('Failed to load SRTM data: %s', ME.message);
        elev_data = []; slope_data = [];
    end
else
    disp('  -> SRTM data not found. To include it, run download_srtm.py and process_srtm.sh');
    elev_data = []; slope_data = [];
end

%% 2.95 Module 1.95: Load Auxiliary Features (ERA5 Precipitation)
disp('Running Module 1.95: Fetching & Loading ERA5 Precipitation...');
precip_file = fullfile(params.data_dir, 'raw', 'era5_precip_monthly.nc');
if ~exist(precip_file, 'file')
    cmd = sprintf('"%s" src\\preprocessing\\download_aux_data.py data\\raw', params.python_cmd);
    status = system(cmd);
    if status ~= 0
        warning('Python script failed. Aux data might not be updated.');
    end
end

try
    precip_raw = double(ncread(precip_file, 'tp'));
    [nx, ny, nt] = size(grace_grid.twsa);
    if ndims(precip_raw) <= 2
        precip_2d = imresize(precip_raw, [nx, ny]);
        precip_data = repmat(precip_2d, [1, 1, nt]);
    else
        if size(precip_raw, 3) == nt
            precip_data = imresize3(precip_raw, [nx, ny, nt]);
        else
            n_p_slices = size(precip_raw, 3);
            precip_spat = zeros(nx, ny, n_p_slices);
            for p_i = 1:n_p_slices
                precip_spat(:,:,p_i) = imresize(precip_raw(:,:,p_i), [nx, ny]);
            end
            precip_data = imresize3(precip_spat, [nx, ny, nt]);
        end
    end
catch ME
    warning('Failed to load ERA5 Precipitation: %s', ME.message);
    precip_data = [];
end


%% 3. Module 2: Deep Learning Downscaling
disp('Running Module 2: Deep Learning Downscaling...');
% Get spatial dimensions from preprocessed grid (e.g., [Height, Width, Channels])
[h, w, ~] = size(grace_grid.twsa);

% Determine number of input channels based on available data
num_channels = 2; % Coarse GRACE (Channel 1) + GLDAS (Channel 2) baseline
feature_names = 'Coarse-GRACE + GLDAS';

if ~isempty(ndvi_data)
    num_channels = num_channels + 1;
    feature_names = [feature_names, ' + NDVI'];
end
if ~isempty(elev_data) && ~isempty(slope_data)
    num_channels = num_channels + 2; % Elevation and Slope
    feature_names = [feature_names, ' + SRTM(Elev,Slope)'];
end

if ~isempty(precip_data)
    num_channels = num_channels + 1;
    feature_names = [feature_names, ' + ERA5'];
end

inputSize = [h, w, num_channels];
fprintf('  -> Using %d-Channel Features (%s) for downscaling.\n', num_channels, feature_names);

% Build and train the Convolutional Autoencoder
dl_model = build_downscaling_model(inputSize);
[trained_model, downscaled_twsa] = train_downscaling_model(dl_model, grace_grid, gldas_grid, ndvi_data, elev_data, slope_data, precip_data);

%% 4. Module 3: Signal Separation & Conversion
disp('Running Module 3: Vertical Signal Separation...');
gws_grid = isolate_gws(downscaled_twsa, gldas_grid);

% Generate spatially distributed Specific Yield (Sy) map using CGWB in-situ data
% Sy is computed empirically per-district as the ratio of standard deviations: std(GWS) / std(GWL_insitu)
sy_map = estimate_specific_yield(gws_grid, grace_grid, params);

gwl_grid = convert_gws_to_gwl(gws_grid, sy_map);

% Apply geographic masking to isolate the southern West Bengal depletion zone
shapefile_path = 'c:\SILIKA\GW_Funnel\code\data\raw\West Bengal\District_shape_West_Bengal.shp';
if exist(shapefile_path, 'file')
    disp('Applying geographic mask for southern West Bengal districts...');
    gwl_grid = apply_shapefile_mask(gwl_grid, grace_grid.lon, grace_grid.lat, shapefile_path, 24.5);
    gws_grid = apply_shapefile_mask(gws_grid, grace_grid.lon, grace_grid.lat, shapefile_path, 24.5);
    downscaled_twsa = apply_shapefile_mask(downscaled_twsa, grace_grid.lon, grace_grid.lat, shapefile_path, 24.5);
end

%% 5. Module 4: Hydrodynamic & Causal Modeling
disp('Running Module 4: Hydro-Causal Analysis & Funnel Modeling...');

disp('  -> Loading Pumping data for Causal Modeling...');
try
    pump_file = fullfile(params.data_dir, 'raw', 'pumping_monthly.nc');
    pump_raw = ncread(pump_file, 'pumping');
    
    % Resize to match GWL Grid [nx, ny, nt]
    [nx, ny, nt] = size(gwl_grid);
    pumping_data = imresize3(pump_raw, [nx, ny, nt]);
    
    % Execute Hydro-Causal Modeling & Multi-Epoch Funnel Fitting
    [causal_links] = liang_causal_flow(gwl_grid, precip_data, pumping_data);
    
    % Multi-Epoch 3D Depletion Funnel Modeling & Coupling (Epoch 1, 2, 3 & Overall)
    time_vec = [];
    if isfield(grace_grid, 'time') && ~isempty(grace_grid.time)
        time_vec = grace_grid.time;
    end
    [multi_funnel_results] = fit_multi_epoch_funnels(gwl_grid, pumping_data, precip_data, params, time_vec);
catch ME
    warning('Failed to load or process aux data for Module 4: %s', ME.message);
    causal_links = []; multi_funnel_results = [];
end

%% 5.5 Module 4.5: Standardized In-Situ Validation (CGWB Station Wells)
disp('Running Module 4.5: Standardized In-Situ CGWB Well Validation...');
val_results = [];
cgwb_file = fullfile(params.data_dir, 'in_situ', 'cgwb_wells.xlsx');
if exist(cgwb_file, 'file')
    try
        val_results = validate_with_cgwb(gwl_grid, grace_grid, params, gws_grid);
    catch ME
        warning('Failed during in-situ CGWB validation: %s', ME.message);
    end
else
    disp('  -> CGWB wells file not found in data/in_situ/. Skipping validation.');
end

%% 6. Module 5: Publication-Grade 7-Figure Suite
disp('Running Module 5: Publication-Grade 7-Figure Suite Generation...');
try
    generate_visualizations(gwl_grid, causal_links, multi_funnel_results, params, val_results, ...
                            downscaled_twsa, grace_grid, gldas_grid);
catch ME
    warning('Failed to generate visualizations: %s', ME.message);
end

%% 7. Module 6: GIS GeoTIFF & Spatial Raster Export
disp('Running Module 6: GIS GeoTIFF & Spatial Raster Export...');
try
    export_geotiff(downscaled_twsa, gwl_grid, causal_links, multi_funnel_results, params);
catch ME
    warning('Failed to export GeoTIFF rasters: %s', ME.message);
end

disp('--- Pipeline Execution Finished Successfully ---');



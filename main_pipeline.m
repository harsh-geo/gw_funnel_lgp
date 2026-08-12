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
disp('Running Module 1.75: Loading Auxiliary Features...');
modis_raw_file = fullfile(params.data_dir, 'raw', 'modis_ndvi.nc');
if exist(modis_raw_file, 'file')
    disp('  -> Found MODIS NDVI data. Loading and regridding...');
    try
        % Read NDVI data - handles both CDO mergetime format and GDAL multi-band format
        info = ncinfo(modis_raw_file);
        var_name = info.Variables(end).Name; % Typically the last variable contains the data
        ndvi_raw = ncread(modis_raw_file, var_name);
        
        % Resize to match GRACE Grid [nx, ny, nt]
        [nx, ny, nt] = size(grace_grid.twsa);
        ndvi_data = imresize3(ndvi_raw, [nx, ny, nt]);
        
        % Apply MODIS scale factor (0.0001) if not already applied
        if max(ndvi_data(:)) > 1.0
            ndvi_data = double(ndvi_data) * 0.0001;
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
        elev_raw = ncread(srtm_elev_file, 'Band1');
        slope_raw = ncread(srtm_slope_file, 'Band1');
        
        [nx, ny, nt] = size(grace_grid.twsa);
        % SRTM is static, so we replicate it across the time dimension
        elev_data = repmat(elev_raw, [1, 1, nt]);
        slope_data = repmat(slope_raw, [1, 1, nt]);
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
% Call the Python script to download or generate the data
cmd = sprintf('"%s" src\\preprocessing\\download_aux_data.py data\\raw', params.python_cmd);
status = system(cmd);
if status ~= 0
    warning('Python script failed. Aux data might not be updated.');
end

try
    precip_raw = ncread('data\raw\era5_precip_monthly.nc', 'tp');
    [nx, ny, nt] = size(grace_grid.twsa);
    precip_data = imresize3(precip_raw, [nx, ny, nt]);
catch ME
    warning('Failed to load ERA5 Precipitation: %s', ME.message);
    precip_data = [];
end

%% 3. Module 2: Deep Learning Downscaling
disp('Running Module 2: Deep Learning Downscaling...');
% Get spatial dimensions from preprocessed grid (e.g., [Height, Width, Channels])
[h, w, ~] = size(grace_grid.twsa);

% Determine number of input channels based on available data
num_channels = 1; % GLDAS is the baseline (1 channel)
feature_names = 'GLDAS';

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
% Default placeholder for Specific Yield (Assumption)
sy_map = 0.1; 
gws_grid = isolate_gws(downscaled_twsa, gldas_grid);
gwl_grid = convert_gws_to_gwl(gws_grid, sy_map);

%% 5. Module 4: Hydrodynamic & Causal Modeling
disp('Running Module 4: Hydro-Causal Analysis...');

disp('  -> Loading Pumping data for Causal Modeling...');
try
    pump_raw = ncread('data\raw\pumping_monthly.nc', 'pumping');
    
    % Resize to match GWL Grid [nx, ny, nt]
    [nx, ny, nt] = size(gwl_grid);
    pumping_data = imresize3(pump_raw, [nx, ny, nt]);
    
    % Execute Analysis Models
    [tfn_results] = fit_tfn_model(gwl_grid, precip_data);
    [causal_links] = liang_causal_flow(gwl_grid, precip_data, pumping_data);
    [funnel_params] = fit_3d_funnel(gwl_grid, params);
catch ME
    warning('Failed to load or process aux data for Module 4: %s', ME.message);
    tfn_results = []; causal_links = []; funnel_params = [];
end

%% 6. Module 5: Visualization & Output Generation
disp('Running Module 5: Visualization & Output Generation...');
try
    generate_visualizations(gwl_grid, tfn_results, causal_links, funnel_params, params);
catch ME
    warning('Failed to generate visualizations: %s', ME.message);
end

disp('--- Pipeline Execution Finished ---');

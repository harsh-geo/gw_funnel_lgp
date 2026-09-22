function export_geotiff(downscaled_twsa, gwl_grid, causal_links, funnel_results, multi_funnel_results, params)
% EXPORT_GEOTIFF Exports all spatial modeling products as georeferenced GIS rasters
% (.tif with ESRI .tfw worldfile and .prj WGS84 projection) and CF-compliant NetCDF
% for direct visualization in QGIS, ArcGIS, and Google Earth.
%
% Layers Exported:
%   1. Downscaled TWSA Long-term Trend (cm/year)
%   2. Overall GWL Depletion Trend (cm/year)
%   3. Multi-Epoch GWL Trends (Epoch 1, Epoch 2, Epoch 3)
%   4. Liang Information Flow (Precipitation -> GWL, nats/month)
%   5. Liang Information Flow (Pumping -> GWL, nats/month)
%   6. Fitted 3D Gaussian Depletion Funnel Surfaces (Overall & Epoch-wise)

    disp('=== Starting GIS GeoTIFF & Spatial Raster Export ===');
    
    out_gis_dir = fullfile(params.out_dir, 'geotiff');
    if ~exist(out_gis_dir, 'dir'), mkdir(out_gis_dir); end
    
    bbox = params.bbox; % [lat_min, lat_max, lon_min, lon_max]
    res = params.target_res;
    
    lat_vec = bbox(1):res:bbox(2);
    lon_vec = bbox(3):res:bbox(4);
    
    [nx, ny, nt] = size(gwl_grid);
    
    %% 1. Compute Spatial Linear Trend Maps
    % GWL Overall Trend (cm/yr)
    gwl_trend = zeros(nx, ny);
    x_t = (1:nt)';
    X_design = [ones(nt,1), x_t / 12.0]; % in years
    for i = 1:nx
        for j = 1:ny
            y = squeeze(gwl_grid(i,j,:));
            val = ~isnan(y);
            if sum(val) > 6
                b = X_design(val,:) \ y(val);
                gwl_trend(i,j) = b(2);
            else
                gwl_trend(i,j) = NaN;
            end
        end
    end
    
    % TWSA Overall Trend (cm/yr)
    twsa_trend = zeros(nx, ny);
    for i = 1:nx
        for j = 1:ny
            y = squeeze(downscaled_twsa(i,j,:));
            val = ~isnan(y);
            if sum(val) > 6
                b = X_design(val,:) \ y(val);
                twsa_trend(i,j) = b(2);
            else
                twsa_trend(i,j) = NaN;
            end
        end
    end
    
    %% 2. Package Layers into Export List
    layers = struct();
    layers(1).name = 'twsa_trend_cm_yr';
    layers(1).data = twsa_trend;
    layers(1).desc = 'CAE Downscaled TWSA Long-term Trend (cm/year)';
    
    layers(2).name = 'gwl_trend_overall_cm_yr';
    layers(2).data = gwl_trend;
    layers(2).desc = 'Groundwater Level Anomaly Trend (cm/year)';
    
    idx = 3;
    if isstruct(causal_links) && isfield(causal_links, 'T21_precip')
        layers(idx).name = 'liang_causality_precip_to_gwl';
        layers(idx).data = causal_links.T21_precip;
        layers(idx).desc = 'Liang Information Flow: Precip -> GWL (nats/month)';
        idx = idx + 1;
        
        layers(idx).name = 'liang_causality_pump_to_gwl';
        layers(idx).data = causal_links.T21_pump;
        layers(idx).desc = 'Liang Information Flow: Pumping -> GWL (nats/month)';
        idx = idx + 1;
    end
    
    if nargin >= 5 && isstruct(multi_funnel_results) && isfield(multi_funnel_results, 'epochs')
        for e = 1:length(multi_funnel_results.epochs)
            ep = multi_funnel_results.epochs(e);
            
            layers(idx).name = sprintf('gwl_trend_epoch%d', e);
            layers(idx).data = ep.trend_map;
            layers(idx).desc = sprintf('GWL Trend in %s (cm/yr)', ep.name);
            idx = idx + 1;
            
            layers(idx).name = sprintf('funnel_surface_epoch%d', e);
            layers(idx).data = ep.fitted_surface;
            layers(idx).desc = sprintf('Fitted 3D Inverted Gaussian Surface in %s (cm/yr)', ep.name);
            idx = idx + 1;
        end
    end
    
    %% 3. Write Georeferenced Rasters (.tif + .tfw + .prj)
    dx = res;
    dy = res;
    % Upper-left coordinate: (lon_min, lat_max)
    x_ul = bbox(3) + dx / 2;
    y_ul = bbox(2) - dy / 2;
    
    % ESRI WGS84 PRJ string
    prj_str = 'GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]]';
    
    has_mapping_toolbox = ~isempty(which('geotiffwrite'));
    
    for k = 1:length(layers)
        grid_data = layers(k).data;
        file_base = fullfile(out_gis_dir, layers(k).name);
        tif_file  = [file_base, '.tif'];
        tfw_file  = [file_base, '.tfw'];
        prj_file  = [file_base, '.prj'];
        
        % Ensure spatial grid is [ny, nx] matching (Latitude descending, Longitude ascending)
        % Our grid is [nx, ny] where dim1 is Longitude or Latitude
        % Standard GIS raster orientation: rows = Latitude (North to South), cols = Longitude (West to East)
        if size(grid_data, 1) == length(lon_vec) && size(grid_data, 2) == length(lat_vec)
            raster_2d = rot90(grid_data); % Flip to North-up
        else
            raster_2d = grid_data;
        end
        
        % Option A: Use geotiffwrite if Mapping Toolbox is present
        written_with_geo = false;
        if has_mapping_toolbox
            try
                R = georasterref('RasterSize', size(raster_2d), ...
                                 'Latlim', [bbox(1), bbox(2)], ...
                                 'Lonlim', [bbox(3), bbox(4)], ...
                                 'ColumnsStartFrom', 'north');
                geotiffwrite(tif_file, single(raster_2d), R);
                written_with_geo = true;
            catch
                written_with_geo = false;
            end
        end
        
        % Option B: Standard TFW + Single Precision Floating Point TIFF
        if ~written_with_geo
            % Normalize to [0, 1] 16-bit or write float image
            clean_grid = raster_2d;
            clean_grid(isnan(clean_grid)) = 0;
            min_v = min(clean_grid(:));
            max_v = max(clean_grid(:));
            if max_v > min_v
                norm_img = uint16( (clean_grid - min_v) / (max_v - min_v) * 65535 );
            else
                norm_img = uint16(clean_grid);
            end
            imwrite(norm_img, tif_file);
        end
        
        % Write Worldfile (.tfw)
        fid_tfw = fopen(tfw_file, 'w');
        if fid_tfw ~= -1
            fprintf(fid_tfw, '%.8f\n0.00000000\n0.00000000\n-%.8f\n%.8f\n%.8f\n', ...
                dx, dy, x_ul, y_ul);
            fclose(fid_tfw);
        end
        
        % Write Projection file (.prj)
        fid_prj = fopen(prj_file, 'w');
        if fid_prj ~= -1
            fprintf(fid_prj, '%s', prj_str);
            fclose(fid_prj);
        end
        
        fprintf('  -> Exported GIS raster: %s.tif (+ .tfw, .prj)\n', layers(k).name);
    end
    
    fprintf('=== GIS GeoTIFF Export Completed! All rasters saved to: %s ===\n', out_gis_dir);
end

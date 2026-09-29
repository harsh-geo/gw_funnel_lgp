function masked_grid = apply_shapefile_mask(grid_data, lon_vec, lat_vec, shapefile_path, lat_thresh)
    % Reads a shapefile, filters polygons south of lat_thresh, and masks the grid.
    
    S = shaperead(shapefile_path);
    south_polys = [];
    target_districts = [];
    
    for i = 1:length(S)
        if mean(S(i).Y, 'omitnan') < lat_thresh
            south_polys = [south_polys; S(i)];
            if isfield(S(i), 'NAME')
                target_districts = [target_districts; string(S(i).NAME)];
            end
        end
    end
    
    disp('  -> Filtering analysis strictly to districts south of the neck:');
    disp(target_districts');
    
    % Create a 2D meshgrid of the lon/lat vectors
    [LON, LAT] = ndgrid(lon_vec, lat_vec);
    
    % Initialize a 2D boolean mask
    in_shape_mask = false(size(LON));
    
    % For each polygon, find points inside
    for i = 1:length(south_polys)
        in_shape_mask = in_shape_mask | inpolygon(LON, LAT, south_polys(i).X, south_polys(i).Y);
    end
    
    % Apply the 2D mask to the 3D grid_data (nx, ny, nt)
    masked_grid = grid_data;
    [nx, ny, nt] = size(grid_data);
    
    for t = 1:nt
        slice = masked_grid(:,:,t);
        slice(~in_shape_mask) = NaN;
        masked_grid(:,:,t) = slice;
    end
    
    disp(sprintf('  -> Spatial masking complete. Kept %d pixels.', sum(in_shape_mask(:))));
end

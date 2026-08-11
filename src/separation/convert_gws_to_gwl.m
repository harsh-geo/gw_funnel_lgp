function gwl_grid = convert_gws_to_gwl(gws_grid, sy_map)
% CONVERT_GWS_TO_GWL Converts Groundwater Storage (GWS) anomalies (in cm)
% to physical Groundwater Level (GWL) anomalies using a Specific Yield map.
%
% Inputs:
%   gws_grid - A 3D array (Height x Width x Time) of GWS anomalies in cm.
%   sy_map   - A 2D array (Height x Width) or a scalar representing the 
%              Specific Yield (Sy) of the unconfined aquifer system.
%
% Outputs:
%   gwl_grid - A 3D array of Groundwater Level anomalies in cm.

    disp('  -> Converting GWS to Groundwater Level (GWL)...');
    
    % Check if sy_map is a scalar (placeholder default)
    if isscalar(sy_map)
        disp(['  -> NOTE: Using a default constant Specific Yield of ' num2str(sy_map) ' for all pixels.']);
        disp('  -> NOTE: (Assumption: High-resolution Sy map not currently available).');
    else
        disp('  -> Applying spatially distributed Specific Yield map.');
        % Ensure sy_map spatial dimensions match GWS
        [h_g, w_g, ~] = size(gws_grid);
        [h_s, w_s] = size(sy_map);
        if (h_g ~= h_s) || (w_g ~= w_s)
            error('Specific Yield map dimensions (%dx%d) do not match GWS grid (%dx%d).', h_s, w_s, h_g, w_g);
        end
    end
    
    % GWL = GWS / Sy
    % Note: sy_map will broadcast over the time dimension automatically in newer MATLAB, 
    % but bsxfun ensures compatibility across versions.
    gwl_grid = bsxfun(@rdivide, gws_grid, sy_map);
    
    disp('  -> GWL conversion complete.');
end

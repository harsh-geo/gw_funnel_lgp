function gws_grid = isolate_gws(downscaled_twsa, gldas_grid)
% ISOLATE_GWS Separates the Groundwater Storage (GWS) signal from the
% downscaled Total Water Storage Anomaly (TWSA).
%
% Inputs:
%   downscaled_twsa - A 3D array (Height x Width x Time) of high-resolution TWSA.
%   gldas_grid      - A struct containing the high-resolution GLDAS components,
%                     specifically 'total_water' which is the sum of soil
%                     moisture, snow water equivalent, and canopy water.
%
% Outputs:
%   gws_grid - A 3D array (Height x Width x Time) of isolated GWS anomalies.

    disp('  -> Isolating Groundwater Storage (GWS) from TWSA...');
    
    % Ensure spatial and temporal dimensions match before subtraction
    [h_t, w_t, t_t] = size(downscaled_twsa);
    [h_g, w_g, t_g] = size(gldas_grid.total_water);
    
    if (h_t ~= h_g) || (w_t ~= w_g) || (t_t ~= t_g)
        disp('  -> Adjusting GLDAS dimensions to match downscaled TWSA...');
        gldas_aligned = imresize3(double(gldas_grid.total_water), [h_t, w_t, t_t]);
    else
        gldas_aligned = gldas_grid.total_water;
    end
    
    % Vertical Mass Budget Disaggregation:
    % Delta GWS = Delta TWS - (Delta SMS + Delta SWE + Delta CAN)
    % Note: In deltaic basins (Lower Ganga), surface water storage (SWS) variations
    % in major active rivers/wetlands are partially buffered or subsumed into 
    % unconfined alluvial storage anomalies during post-monsoon baseflow periods.
    gws_grid = downscaled_twsa - gldas_aligned;
    
    disp('  -> GWS signal successfully isolated.');
end

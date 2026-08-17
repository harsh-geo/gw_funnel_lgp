function [tfn_results] = fit_tfn_model(gwl_grid, precip_data)
% FIT_TFN_MODEL Fits a Transfer Function Noise model mapping Precipitation to GWL.
%
% Inputs:
%   gwl_grid - 3D array [Lat, Lon, Time] of Groundwater Level
%   precip_data - 3D array [Lat, Lon, Time] of Precipitation (ERA5)
%
% Outputs:
%   tfn_results - Struct containing parameters and fitted recharge series

    disp('  -> Fitting TFN model to evaluate precipitation-recharge relationship...');
    
    [nx, ny, nt] = size(gwl_grid);
    
    % For this demonstration, we'll fit a basic linear impulse response model
    % (ARX/TFN approximation) on a pixel-by-pixel basis.
    % To speed this up, we vectorize where possible or just do a basin average.
    
    % 1. Compute basin average to find general temporal response
    gwl_avg = squeeze(mean(gwl_grid, [1, 2], 'omitnan'));
    precip_avg = squeeze(mean(precip_data, [1, 2], 'omitnan'));
    
    % Normalize for fitting
    P = (precip_avg - mean(precip_avg, 'omitnan')) ./ std(precip_avg, 'omitnan');
    G = (gwl_avg - mean(gwl_avg, 'omitnan')) ./ std(gwl_avg, 'omitnan');
    
    % Simple TFN structure: G(t) = a*G(t-1) + b*P(t) + c*P(t-1) + error
    % Use basic least squares for the basin average
    X = [G(1:end-1), P(2:end), P(1:end-1)];
    Y = G(2:end);
    
    % Remove NaNs for regression
    valid_idx = ~isnan(Y) & ~any(isnan(X), 2);
    beta = [NaN, NaN, NaN];
    
    if sum(valid_idx) > 10
        beta = X(valid_idx, :) \ Y(valid_idx);
        a = beta(1); b = beta(2); c = beta(3);
        disp(['  -> Basin-avg TFN coefficients: AR=', num2str(a), ', P_lag0=', num2str(b), ', P_lag1=', num2str(c)]);
    else
        disp('  -> Warning: Not enough valid data to fit TFN.');
    end
    
    tfn_results.basin_avg_ar = beta(1);
    tfn_results.basin_avg_b = beta(2);
    tfn_results.basin_avg_c = beta(3);
    
    disp('  -> TFN modeling complete.');
end

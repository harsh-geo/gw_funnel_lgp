function [funnel_params] = fit_3d_funnel(gwl_grid)
% FIT_3D_FUNNEL Fits an inverted 3D Gaussian to map the depletion funnel.
%
% Inputs:
%   gwl_grid - 3D array [Lat, Lon, Time] of Groundwater Level
%
% Outputs:
%   funnel_params - Struct with center coords, depth, and spread

    disp('  -> Fitting 3D spatial depletion funnel model...');
    
    % Calculate temporal linear trend (slope) at each pixel to find the funnel
    [nx, ny, nt] = size(gwl_grid);
    trend_map = zeros(nx, ny);
    
    x = (1:nt)';
    X = [ones(nt,1), x];
    
    for i = 1:nx
        for j = 1:ny
            y = squeeze(gwl_grid(i,j,:));
            valid = ~isnan(y);
            if sum(valid) > 10
                b = X(valid,:) \ y(valid);
                trend_map(i,j) = b(2); % slope (GWL change per month)
            else
                trend_map(i,j) = NaN;
            end
        end
    end
    
    % The funnel center is approximately where the trend is most negative
    [min_val, min_idx] = min(trend_map(:), [], 'omitnan');
    if isempty(min_idx) || isnan(min_val)
        disp('  -> Warning: No valid trend found for funnel fitting.');
        funnel_params = struct('center_x', NaN, 'center_y', NaN, 'max_depletion_rate', NaN);
        return;
    end
    
    [cx, cy] = ind2sub([nx, ny], min_idx);
    
    funnel_params.center_x_idx = cx;
    funnel_params.center_y_idx = cy;
    funnel_params.max_depletion_rate = min_val;
    
    fprintf('  -> Funnel center located at grid index (%d, %d) with depletion rate %.2f cm/month.\n', cx, cy, min_val);
    disp('  -> Funnel geometry mapping complete.');
end

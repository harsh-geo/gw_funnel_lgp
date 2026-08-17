function [funnel_params] = fit_3d_funnel(gwl_grid, params)
% FIT_3D_FUNNEL Fits an inverted 3D Gaussian to map the depletion funnel.
%
% Inputs:
%   gwl_grid - 3D array [Lat, Lon, Time] of Groundwater Level
%   params   - Project parameters struct (optional, for target_res and bbox)
%
% Outputs:
%   funnel_params - Struct with center coords, depth, and spread

    disp('  -> Fitting non-linear 3D spatial depletion funnel model (Gaussian)...');
    
    if nargin < 2
        params = struct();
    end
    if ~isfield(params, 'target_res')
        params.target_res = 0.0625;
    end
    if ~isfield(params, 'bbox')
        params.bbox = [21.5, 27.5, 85.5, 89.9];
    end
    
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
                % slope (GWL change per month) * 12 to get cm/year
                trend_map(i,j) = b(2) * 12; 
            else
                trend_map(i,j) = NaN;
            end
        end
    end
    
    % Prepare data for fitting
    [X_grid, Y_grid] = ndgrid(1:nx, 1:ny);
    
    valid_idx = ~isnan(trend_map);
    x_data = [X_grid(valid_idx), Y_grid(valid_idx)];
    z_data = trend_map(valid_idx);
    
    if isempty(z_data)
        disp('  -> Warning: No valid trend found for funnel fitting.');
        funnel_params = struct('center_x_idx', NaN, 'center_y_idx', NaN, 'max_depletion_rate', NaN, ...
                               'sigma_x', NaN, 'sigma_y', NaN, 'Z0', NaN, 'volumetric_loss_km3_yr', NaN);
        return;
    end
    
    % Initial guess
    [min_val, min_idx] = min(z_data);
    x0_init = x_data(min_idx, 1);
    y0_init = x_data(min_idx, 2);
    
    % Background trend roughly the median or 90th percentile
    Z0_init = median(z_data); 
    A_init = Z0_init - min_val;
    if A_init <= 0
        A_init = 1; % ensure positive
    end
    sig_x_init = nx / 10;
    sig_y_init = ny / 10;
    if sig_x_init == 0; sig_x_init = 1; end
    if sig_y_init == 0; sig_y_init = 1; end
    
    % Theta = [A, x0, y0, sigma_x, sigma_y, Z0]
    theta0 = [A_init, x0_init, y0_init, sig_x_init, sig_y_init, Z0_init];
    
    % Bounds
    lb = [0, 1, 1, 0.1, 0.1, min(z_data)-100];
    ub = [1000, nx, ny, nx, ny, max(z_data)+100];
    
    % Model function: f(x,y) = -A * exp( -((x-x0)^2/(2*sx^2) + (y-y0)^2/(2*sy^2)) ) + Z0
    % x_data(:,1) is x, x_data(:,2) is y
    fun = @(theta, x_data) -theta(1) * exp( - ( (x_data(:,1) - theta(2)).^2 ./ (2*theta(4)^2) + (x_data(:,2) - theta(3)).^2 ./ (2*theta(5)^2) ) ) + theta(6);
    
    % Optimization
    try
        % Need Optimization Toolbox for lsqcurvefit
        options = optimoptions('lsqcurvefit', 'Display', 'off');
        theta_opt = lsqcurvefit(fun, theta0, x_data, z_data, lb, ub, options);
    catch
        disp('  -> lsqcurvefit failed or unavailable, falling back to fminsearch...');
        obj_fun = @(theta) sum( (fun(theta, x_data) - z_data).^2 );
        theta_opt = fminsearch(obj_fun, theta0);
    end
    
    A_opt = theta_opt(1);
    x0_opt = theta_opt(2);
    y0_opt = theta_opt(3);
    sig_x_opt = theta_opt(4);
    sig_y_opt = theta_opt(5);
    Z0_opt = theta_opt(6);
    
    % Calculate Volumetric Loss (km^3/year)
    mean_lat = mean(params.bbox(1:2));
    dx_km = params.target_res * 111.32 * cosd(mean_lat);
    dy_km = params.target_res * 111.32;
    pixel_area_km2 = dx_km * dy_km;
    
    % Total Volume of 2D Gaussian = 2 * pi * A * sig_x * sig_y
    % Here A is in cm/year. Convert A to km/year: A * 1e-5
    A_km = A_opt * 1e-5;
    
    % The integral of exp(-x^2/(2s^2)) over x, y is 2 * pi * sig_x * sig_y (in pixel area units)
    vol_loss_km3_yr = 2 * pi * A_km * sig_x_opt * sig_y_opt * pixel_area_km2;
    
    % Interpolate to geographic coordinates
    lon_target = params.bbox(3) : params.target_res : params.bbox(4);
    lat_target = params.bbox(1) : params.target_res : params.bbox(2);
    
    if ~isnan(x0_opt) && ~isnan(y0_opt)
        center_lon = interp1(1:length(lon_target), lon_target, x0_opt, 'linear', 'extrap');
        center_lat = interp1(1:length(lat_target), lat_target, y0_opt, 'linear', 'extrap');
    else
        center_lon = NaN;
        center_lat = NaN;
    end
    
    funnel_params.center_x_idx = round(x0_opt);
    funnel_params.center_y_idx = round(y0_opt);
    funnel_params.center_x_continuous = x0_opt;
    funnel_params.center_y_continuous = y0_opt;
    funnel_params.center_lon = center_lon;
    funnel_params.center_lat = center_lat;
    funnel_params.max_depletion_rate = A_opt; % A (cm/year)
    funnel_params.sigma_x = sig_x_opt;
    funnel_params.sigma_y = sig_y_opt;
    funnel_params.Z0 = Z0_opt;
    funnel_params.volumetric_loss_km3_yr = vol_loss_km3_yr;
    
    fprintf('  -> Funnel center located at (Lon: %.3f, Lat: %.3f) with depletion depth %.2f cm/yr.\n', center_lon, center_lat, A_opt);
    fprintf('  -> Volumetric loss: %.4f km^3/yr.\n', vol_loss_km3_yr);
    disp('  -> Funnel geometry mapping complete.');
end

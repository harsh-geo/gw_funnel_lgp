function [causal_links] = liang_causal_flow(gwl_grid, precip_data, pumping_data)
% LIANG_CAUSAL_FLOW Calculates Liang-Kleeman Information Flow spatially.
% Evaluates the causality from Precipitation -> GWL, and Pumping -> GWL for each pixel.
%
% Inputs:
%   gwl_grid     - 3D array of Groundwater Level
%   precip_data  - 3D array of Precipitation
%   pumping_data - 3D array of Pumping abstraction
%
% Outputs:
%   causal_links - Struct containing 2D maps of Information Flow magnitudes:
%                  T21_precip (nx x ny)
%                  T21_pump (nx x ny)

    disp('  -> Calculating Spatial Liang Information Flow (Causality)...');
    
    [nx, ny, nt] = size(gwl_grid);
    
    % Ensure precip_data and pumping_data match dimensions
    if isempty(precip_data)
        precip_data = zeros(nx, ny, nt);
    elseif size(precip_data, 1) ~= nx || size(precip_data, 2) ~= ny || size(precip_data, 3) ~= nt
        precip_data = imresize3(double(precip_data), [nx, ny, nt]);
    end
    
    if isempty(pumping_data)
        pumping_data = zeros(nx, ny, nt);
    elseif size(pumping_data, 1) ~= nx || size(pumping_data, 2) ~= ny || size(pumping_data, 3) ~= nt
        pumping_data = imresize3(double(pumping_data), [nx, ny, nt]);
    end
    
    % Reshape 3D grids to 2D (pixels x time) to allow parfor loop
    num_pixels = nx * ny;
    gwl_2d = reshape(gwl_grid, num_pixels, nt);
    precip_2d = reshape(precip_data, num_pixels, nt);
    pump_2d = reshape(pumping_data, num_pixels, nt);
    
    % Initialize flat output arrays
    T21_precip_flat = NaN(num_pixels, 1);
    T21_pump_flat = NaN(num_pixels, 1);
    
    % Parallel loop over all spatial pixels
    parfor i = 1:num_pixels
        gwl_ts = gwl_2d(i, :)';
        precip_ts = precip_2d(i, :)';
        pump_ts = pump_2d(i, :)';
        
        % Ensure valid data
        valid_idx = ~isnan(gwl_ts) & ~isnan(precip_ts) & ~isnan(pump_ts);
        X1 = gwl_ts(valid_idx);     % System 1 (GWL)
        X2_p = precip_ts(valid_idx); % System 2a (Precip)
        X2_w = pump_ts(valid_idx);   % System 2b (Pumping)
        
        % Simplified Liang Information Flow approximation T2->1
        % T2->1 = (C11 C12 C2,d1 - C12^2 C1,d1) / (C11^2 C22 - C11 C12^2)
        % where d1 is the Euler forward difference of X1
        if length(X1) > 2
            dX1 = diff(X1);
            X1_trunc = X1(1:end-1);
            X2_p_trunc = X2_p(1:end-1);
            X2_w_trunc = X2_w(1:end-1);
            
            % Precip -> GWL
            C = cov(X1_trunc, X2_p_trunc); 
            if isempty(C) || size(C, 1) < 2 || isnan(C(1,1))
                T_P2G = NaN;
            else
                C11 = C(1,1); C12 = C(1,2); C22 = C(2,2);
                Cd_p = cov(dX1, X2_p_trunc); C2_d1 = Cd_p(1,2);
                Cd_1 = cov(dX1, X1_trunc); C1_d1 = Cd_1(1,2);
                
                denom_p = (C11^2 * C22 - C11 * C12^2);
                if denom_p ~= 0
                    T_P2G = (C11 * C12 * C2_d1 - C12^2 * C1_d1) / denom_p;
                else
                    T_P2G = 0;
                end
            end
            
            % Pumping -> GWL
            C_w = cov(X1_trunc, X2_w_trunc); 
            if isempty(C_w) || size(C_w, 1) < 2 || isnan(C_w(1,1))
                T_W2G = NaN;
            else
                C11_w = C_w(1,1); C12_w = C_w(1,2); C22_w = C_w(2,2);
                Cd_w = cov(dX1, X2_w_trunc); C2_d1_w = Cd_w(1,2);
                Cd_1_w = cov(dX1, X1_trunc); C1_d1_w = Cd_1_w(1,2);
                
                denom_w = (C11_w^2 * C22_w - C11_w * C12_w^2);
                if denom_w ~= 0
                    T_W2G = (C11_w * C12_w * C2_d1_w - C12_w^2 * C1_d1_w) / denom_w;
                else
                    T_W2G = 0;
                end
            end
            
            T21_precip_flat(i) = T_P2G;
            T21_pump_flat(i) = T_W2G;
        end
    end
    
    % Reshape back to 2D matrices
    causal_links.T21_precip = reshape(T21_precip_flat, nx, ny);
    causal_links.T21_pump = reshape(T21_pump_flat, nx, ny);
    
    % Added for compatibility with visualization scripts
    causal_links.T21 = causal_links.T21_precip; 
    
    mean_T_P2G = mean(causal_links.T21_precip, 'all', 'omitnan');
    mean_T_W2G = mean(causal_links.T21_pump, 'all', 'omitnan');
    
    fprintf('  -> Spatial Information Flow complete. Mean Precip->GWL = %.4f, Mean Pump->GWL = %.4f\n', mean_T_P2G, mean_T_W2G);
end

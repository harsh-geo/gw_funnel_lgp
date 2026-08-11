function [causal_links] = liang_causal_flow(gwl_grid, precip_data, pumping_data)
% LIANG_CAUSAL_FLOW Calculates Liang-Kleeman Information Flow.
% Evaluates the causality from Precipitation -> GWL, and Pumping -> GWL.
%
% Inputs:
%   gwl_grid     - 3D array of Groundwater Level
%   precip_data  - 3D array of Precipitation
%   pumping_data - 3D array of Pumping abstraction
%
% Outputs:
%   causal_links - Struct containing Information Flow magnitudes T_P2G, T_W2G

    disp('  -> Calculating Liang Information Flow (Causality)...');
    
    % Compute Basin Averages for causality (simplified to 1D time series)
    % A rigorous spatial mapping would do this per pixel.
    gwl_ts = squeeze(mean(gwl_grid, [1, 2], 'omitnan'));
    precip_ts = squeeze(mean(precip_data, [1, 2], 'omitnan'));
    pump_ts = squeeze(mean(pumping_data, [1, 2], 'omitnan'));
    
    % Ensure lengths match and remove NaNs
    valid_idx = ~isnan(gwl_ts) & ~isnan(precip_ts) & ~isnan(pump_ts);
    X1 = gwl_ts(valid_idx);     % System 1 (GWL)
    X2_p = precip_ts(valid_idx); % System 2a (Precip)
    X2_w = pump_ts(valid_idx);   % System 2b (Pumping)
    
    % Simplified Liang Information Flow approximation T2->1
    % T2->1 = (C11 C12 C2,d1 - C12^2 C1,d1) / (C11^2 C22 - C11 C12^2)
    % where d1 is the Euler forward difference of X1
    if length(X1) > 2
        dX1 = diff(X1);
        X1 = X1(1:end-1);
        X2_p = X2_p(1:end-1);
        X2_w = X2_w(1:end-1);
        
        % Precip -> GWL
        C = cov(X1, X2_p); C11 = C(1,1); C12 = C(1,2); C22 = C(2,2);
        Cd_p = cov(dX1, X2_p); C2_d1 = Cd_p(1,2);
        Cd_1 = cov(dX1, X1); C1_d1 = Cd_1(1,2);
        
        denom_p = (C11^2 * C22 - C11 * C12^2);
        if denom_p ~= 0
            T_P2G = (C11 * C12 * C2_d1 - C12^2 * C1_d1) / denom_p;
        else
            T_P2G = 0;
        end
        
        % Pumping -> GWL
        C_w = cov(X1, X2_w); C11_w = C_w(1,1); C12_w = C_w(1,2); C22_w = C_w(2,2);
        Cd_w = cov(dX1, X2_w); C2_d1_w = Cd_w(1,2);
        
        denom_w = (C11_w^2 * C22_w - C11_w * C12_w^2);
        if denom_w ~= 0
            T_W2G = (C11_w * C12_w * C2_d1_w - C12_w^2 * C1_d1) / denom_w;
        else
            T_W2G = 0;
        end
    else
        T_P2G = 0; T_W2G = 0;
    end
    
    causal_links.T_Precip_to_GWL = T_P2G;
    causal_links.T_Pump_to_GWL = T_W2G;
    
    fprintf('  -> Information Flow: Precip->GWL = %.4f, Pump->GWL = %.4f\n', T_P2G, T_W2G);
    disp('  -> Causal analysis complete.');
end

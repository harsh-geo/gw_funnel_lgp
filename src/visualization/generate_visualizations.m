% src/visualization/generate_visualizations.m
function generate_visualizations(gwl_grid, tfn_results, causal_links, funnel_params, params, val_results)
% generate_visualizations
% Generates standard plots and tables for the GW_Funnel pipeline.

disp('  -> Generating visualizations...');

if nargin < 6
    val_results = [];
end

% Ensure output directories exist
fig_dir = fullfile(params.out_dir, 'figures');
tab_dir = fullfile(params.out_dir, 'tables');
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
if ~exist(tab_dir, 'dir'), mkdir(tab_dir); end

%% 1. Mean Regional GWL Time Series
disp('    - Plotting Mean GWL Time Series...');
try
    % Assuming gwl_grid is [nx, ny, nt]
    [~, ~, nt] = size(gwl_grid);

    % Calculate spatial mean for each time step
    mean_gwl = squeeze(mean(gwl_grid, [1, 2], 'omitnan'));

    % Generate time vector (dummy using baseline if exact dates not provided)
    t_start = params.baseline_period(1);
    t_vec = linspace(t_start, t_start + (nt/12), nt);

    f1 = figure('Visible', 'off');
    plot(t_vec, mean_gwl, 'b-', 'LineWidth', 1.5);
    title('Regional Mean Groundwater Level Anomaly (LGB)');
    xlabel('Year');
    ylabel('GWL Anomaly (cm)');
    grid on;

    saveas(f1, fullfile(fig_dir, 'mean_gwl_timeseries.png'));
    close(f1);
catch ME
    warning('Failed to generate GWL time series: %s', ME.message);
end

%% 2. Spatial Map of Funnel Parameters
disp('    - Plotting Funnel Parameters Map...');
try
    f2 = figure('Visible', 'off');
    
    if isstruct(funnel_params) && isfield(funnel_params, 'center_x_idx')
        % Plot funnel summary graphic
        clf;
        text(0.5, 0.65, sprintf('3D Depletion Funnel Parameters:\n------------------------------------'), ...
             'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.5, 0.45, sprintf('Epicenter Grid: (x=%.1f, y=%.1f)\nMax Depletion: %.2f cm/yr\nSpread: \\sigma_x=%.1f km, \\sigma_y=%.1f km\nVolumetric Loss: %.4f km^3/yr', ...
             funnel_params.center_x_continuous, funnel_params.center_y_continuous, ...
             funnel_params.max_depletion_rate, funnel_params.sigma_x, funnel_params.sigma_y, ...
             funnel_params.volumetric_loss_km3_yr), ...
             'HorizontalAlignment', 'center', 'FontSize', 11);
        axis off;
        title('3D Inverted Gaussian Depletion Funnel Summary');
    else
        % Just plot the matrix if it's numeric
        imagesc(funnel_params);
        colorbar;
        title('3D Funnel Parameter Map');
        xlabel('Longitude index');
        ylabel('Latitude index');
    end
    
    saveas(f2, fullfile(fig_dir, 'funnel_params_map.png'));
    close(f2);
catch ME
    warning('Failed to generate Funnel Params map: %s', ME.message);
end

%% 3. Causal Links Summary
disp('    - Plotting Causal Links Summary...');
try
    f3 = figure('Visible', 'off');

    if isstruct(causal_links) && isfield(causal_links, 'T21')
        % Plot histogram of causal flow values
        histogram(causal_links.T21(:), 50, 'FaceColor', [0.2 0.6 0.8]);
        title('Distribution of Information Flow (Precipitation \rightarrow GWL)');
        xlabel('Information Flow (nats/month)');
        ylabel('Pixel Frequency');
        grid on;
    else
        text(0.5, 0.5, 'Causal links visualization not configured for this data format', 'HorizontalAlignment', 'center');
    end

    saveas(f3, fullfile(fig_dir, 'causal_links_summary.png'));
    close(f3);
catch ME
    warning('Failed to generate causal links summary: %s', ME.message);
end

%% 4. Save TFN Results Table
disp('    - Saving TFN Metrics Table...');
try
    if isstruct(tfn_results)
        t = struct2table(tfn_results, 'AsArray', true);
        writetable(t, fullfile(tab_dir, 'tfn_metrics.csv'));
    elseif ~isempty(tfn_results)
        writematrix(tfn_results, fullfile(tab_dir, 'tfn_metrics.csv'));
    end
catch ME
    warning('Failed to save TFN results table: %s', ME.message);
end

%% 5. In-Situ CGWB Validation Plots
if ~isempty(val_results) && isfield(val_results, 'obs_anomalies')
    disp('    - Plotting CGWB In-Situ Validation Figures...');
    try
        % Figure 5A: Observed vs Predicted GWL Anomaly Scatter
        f4 = figure('Visible', 'off');
        obs = val_results.obs_anomalies;
        sat = val_results.sat_anomalies;
        
        scatter(obs, sat, 20, [0.1 0.4 0.8], 'filled', 'MarkerFaceAlpha', 0.5);
        hold on;
        
        % 1:1 line
        min_val = min([obs; sat]);
        max_val = max([obs; sat]);
        plot([min_val, max_val], [min_val, max_val], 'k--', 'LineWidth', 1.5);
        
        % Linear Fit
        p = polyfit(obs, sat, 1);
        x_fit = linspace(min_val, max_val, 100);
        plot(x_fit, polyval(p, x_fit), 'r-', 'LineWidth', 1.5);
        
        xlabel('CGWB In-Situ GWL Anomaly (m)');
        ylabel('Downscaled Satellite GWL Anomaly (m)');
        title('In-Situ Validation: CGWB Station Wells vs Downscaled GWL');
        grid on;
        
        % Metric box
        metric_str = sprintf('N = %d\nR = %.3f\nR^2 = %.3f\nRMSE = %.2f m\nNSE = %.3f\nPBIAS = %.1f%%', ...
            val_results.N_total, val_results.R, val_results.R2, val_results.RMSE_m, ...
            val_results.NSE, val_results.PBIAS_percent);
        text(0.05, 0.85, metric_str, 'Units', 'normalized', 'FontSize', 10, ...
             'BackgroundColor', [1 1 1 0.8], 'EdgeColor', [0.6 0.6 0.6]);
         
        legend('Station Observations', '1:1 Reference Line', 'Linear Trend Fit', 'Location', 'southeast');
        saveas(f4, fullfile(fig_dir, 'cgwb_validation_scatter.png'));
        close(f4);
        
        % Figure 5B: District-wise Performance Bar Chart
        if isfield(val_results, 'district_table') && ~isempty(val_results.district_table)
            f5 = figure('Visible', 'off');
            dt = val_results.district_table;
            
            subplot(2, 1, 1);
            bar(categorical(dt.District), dt.Pearson_R, 'FaceColor', [0.2 0.7 0.4]);
            ylabel('Pearson Correlation (R)');
            title('District-wise CGWB Well Validation Performance');
            grid on;
            ylim([0, 1]);
            
            subplot(2, 1, 2);
            bar(categorical(dt.District), dt.RMSE_m, 'FaceColor', [0.85 0.35 0.25]);
            ylabel('RMSE (m)');
            xlabel('District');
            grid on;
            
            saveas(f5, fullfile(fig_dir, 'cgwb_district_performance.png'));
            close(f5);
        end
    catch ME
        warning('Failed to generate CGWB validation figures: %s', ME.message);
    end
end

disp('  -> Visualizations completed.');
end


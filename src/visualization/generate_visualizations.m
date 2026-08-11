% src/visualization/generate_visualizations.m
function generate_visualizations(gwl_grid, tfn_results, causal_links, funnel_params, params)
% generate_visualizations
% Generates standard plots and tables for the GW_Funnel pipeline.

disp('  -> Generating visualizations...');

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
    title('Regional Mean Groundwater Level Anomaly');
    xlabel('Year');
    ylabel('GWL Anomaly');
    grid on;

    saveas(f1, fullfile(fig_dir, 'mean_gwl_timeseries.png'));
    close(f1);
catch ME
    warning('Failed to generate GWL time series: %s', ME.message);
end

%% 2. Spatial Map of Funnel Parameters
disp('    - Plotting Funnel Parameters Map...');
    try
        % Assuming funnel_params is a 2D struct or array, let's plot the first field or the array itself
        f2 = figure('Visible', 'off');
        
        if isstruct(funnel_params) && isfield(funnel_params, 'S')
            imagesc(funnel_params.S);
            colorbar;
            title('Storage proxy (S)');
            xlabel('Longitude index');
            ylabel('Latitude index');
        elseif isstruct(funnel_params) && isfield(funnel_params, 'center_x_idx')
            % Just plot a text summary since we only have coordinates and rate
            text(0.5, 0.5, sprintf('Funnel Center: (x=%d, y=%d)\nMax Depletion: %.2f', ...
                 funnel_params.center_x_idx, funnel_params.center_y_idx, funnel_params.max_depletion_rate), ...
                 'HorizontalAlignment', 'center', 'FontSize', 14);
            axis off;
            title('Funnel Parameters Summary');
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
    % causal_links could be a structure with matrix T21 (e.g. Precip->GWL)
    f3 = figure('Visible', 'off');

    if isstruct(causal_links) && isfield(causal_links, 'T21')
        % Plot histogram of causal flow values
        histogram(causal_links.T21(:), 50);
        title('Distribution of Information Flow (Precip -> GWL)');
        xlabel('Information Flow (nats)');
        ylabel('Frequency');
    else
        % Dummy plot if format unknown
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
        % Convert struct to table and save
        t = struct2table(tfn_results, 'AsArray', true);
        writetable(t, fullfile(tab_dir, 'tfn_metrics.csv'));
    else
        % If it's not a struct, try saving as a plain matrix/table if applicable
        writematrix(tfn_results, fullfile(tab_dir, 'tfn_metrics.csv'));
    end
catch ME
    warning('Failed to save TFN results table: %s', ME.message);
end

disp('  -> Visualizations completed.');
end

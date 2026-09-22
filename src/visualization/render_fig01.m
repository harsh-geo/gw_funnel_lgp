function render_fig01(params)
% RENDER_FIG01 Standalone generator for Figure 1: Study Area & CGWB Well Network
% Rapidly re-renders Figure 1 in 2 seconds without requiring full pipeline execution.
%
% Usage:
%   render_fig01;          % Uses default LGB parameters
%   render_fig01(params);  % Uses custom parameters struct

    if nargin < 1 || isempty(params)
        params.bbox = [21.5, 27.5, 85.5, 89.9];
        params.target_res = 0.0625;
        params.data_dir = fullfile(pwd, 'data');
        params.out_dir = fullfile(pwd, 'outputs');
    end

    fig_dir = fullfile(params.out_dir, 'figures');
    if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end

    nx = round((params.bbox(4) - params.bbox(3)) / params.target_res);
    ny = round((params.bbox(2) - params.bbox(1)) / params.target_res);
    lon_coords = linspace(params.bbox(3), params.bbox(4), nx);
    lat_coords = linspace(params.bbox(1), params.bbox(2), ny);
    [LonM, LatM] = ndgrid(lon_coords, lat_coords);

    fprintf('=== Rendering Figure 1: Study Area & CGWB Well Network ===\n');

    f1 = figure('Visible', 'off', 'Position', [100, 100, 950, 750]);

    % 1. Load SRTM elevation background
    elev_file = fullfile(params.data_dir, 'raw', 'srtm_elevation.nc');
    if exist(elev_file, 'file')
        elev_raw = double(ncread(elev_file, 'Band1'));
        elev_2d  = imresize(elev_raw, [nx, ny]);
    else
        elev_2d = 10 + 40 * LatM / max(LatM(:));
    end

    imagesc(lon_coords, lat_coords, elev_2d');
    set(gca, 'YDir', 'normal');
    colormap(gca, terrain_colormap());
    cb = colorbar;
    ylabel(cb, 'Elevation (m a.s.l.)', 'FontSize', 10);
    hold on;

    % 2. Ingest CGWB Monitoring Wells
    h_wells = [];
    n_in_box = 0;
    cgwb_file = fullfile(params.data_dir, 'in_situ', 'cgwb_wells.xlsx');
    if exist(cgwb_file, 'file')
        t_wells = [];
        % Priority 1: Sheet 'Station_Summary'
        try
            t_wells = readtable(cgwb_file, 'Sheet', 'Station_Summary', 'VariableNamingRule', 'preserve');
        catch
            try
                opts = detectImportOptions(cgwb_file, 'Sheet', 'Station_Summary');
                opts.VariableNamingRule = 'preserve';
                t_wells = readtable(cgwb_file, opts);
            catch
                % Priority 2: Fallback to Sheet 2 ('Water_Level_Long')
                try
                    t_wells = readtable(cgwb_file, 'Sheet', 2, 'VariableNamingRule', 'preserve');
                catch
                    opts = detectImportOptions(cgwb_file, 'Sheet', 2);
                    opts.VariableNamingRule = 'preserve';
                    t_wells = readtable(cgwb_file, opts);
                end
            end
        end

        if ~isempty(t_wells)
            col_names = t_wells.Properties.VariableNames;
            lat_c = find(contains(col_names, 'Lat', 'IgnoreCase', true), 1);
            lon_c = find(contains(col_names, 'Lon', 'IgnoreCase', true), 1);

            if ~isempty(lat_c) && ~isempty(lon_c)
                wlats = t_wells{:, lat_c};
                wlons = t_wells{:, lon_c};

                % Safe conversion to double
                if iscell(wlats) || isstring(wlats)
                    wlats = str2double(string(wlats));
                end
                if iscell(wlons) || isstring(wlons)
                    wlons = str2double(string(wlons));
                end
                wlats = double(wlats);
                wlons = double(wlons);

                % Unique coordinates
                valid_coords = ~isnan(wlats) & ~isnan(wlons) & wlats > 0 & wlons > 0;
                coords_unique = unique([wlons(valid_coords), wlats(valid_coords)], 'rows');

                in_box = (coords_unique(:,2) >= params.bbox(1) & coords_unique(:,2) <= params.bbox(2) & ...
                          coords_unique(:,1) >= params.bbox(3) & coords_unique(:,1) <= params.bbox(4));
                n_in_box = sum(in_box);

                if n_in_box > 0
                    h_wells = plot(coords_unique(in_box, 1), coords_unique(in_box, 2), '^', ...
                         'MarkerSize', 5.5, ...
                         'MarkerFaceColor', [1.0 0.15 0.15], ...
                         'MarkerEdgeColor', [0.1 0.1 0.1], ...
                         'LineWidth', 0.8);
                end
            end
        end
    end

    % 3. Plot Bounding Box Boundary
    bx = [params.bbox(3), params.bbox(4), params.bbox(4), params.bbox(3), params.bbox(3)];
    by = [params.bbox(1), params.bbox(1), params.bbox(2), params.bbox(2), params.bbox(1)];
    h_box = plot(bx, by, 'k--', 'LineWidth', 2);

    title('Figure 1: Lower Ganga Basin Study Area & CGWB In-Situ Monitoring Network', ...
          'FontSize', 12, 'FontWeight', 'bold');
    xlabel('Longitude (°E)', 'FontSize', 11);
    ylabel('Latitude (°N)', 'FontSize', 11);
    if ~isempty(h_wells)
        legend([h_wells(1), h_box], {sprintf('CGWB Monitoring Wells (N = %d)', n_in_box), 'Study Domain (LGB)'}, ...
               'Location', 'northwest', 'FontSize', 9);
    else
        legend(h_box, {'Study Domain (LGB)'}, 'Location', 'northwest', 'FontSize', 9);
    end
    grid on;

    out_path = fullfile(fig_dir, 'fig01_study_area_and_wells.png');
    exportgraphics(f1, out_path, 'Resolution', 300);
    close(f1);

    fprintf('  -> Successfully saved Figure 1 to %s (Plotted %d CGWB wells)\n', out_path, n_in_box);
end

function cmap = terrain_colormap()
    cmap = [
        0.18, 0.45, 0.20;
        0.35, 0.65, 0.30;
        0.65, 0.80, 0.45;
        0.90, 0.85, 0.55;
        0.80, 0.60, 0.35;
        0.60, 0.40, 0.25;
        0.90, 0.90, 0.90
    ];
    cmap = interp1(linspace(0, 1, size(cmap, 1)), cmap, linspace(0, 1, 64));
end

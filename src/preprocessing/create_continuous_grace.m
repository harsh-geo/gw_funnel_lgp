function [twsa_continuous, time_continuous, lat_g, lon_g] = create_continuous_grace(grace_nc_file, ~)
% CREATE_CONTINUOUS_GRACE Reads the raw GRACE files and aligns them to a
% strictly continuous monthly timeline, inserting NaNs for missing months.
%
% Inputs:
%   grace_nc_file - Path to raw GRACE NetCDF file
%   grace_mat_file - Path to GRACE dates MAT file
%
% Outputs:
%   twsa_continuous - 3D Array [lon, lat, continuous_time] with NaNs inserted
%   time_continuous - Array of decimal years for the continuous timeline
%   lat_g, lon_g - Latitude and longitude vectors

    disp('  -> Loading GRACE dates and standardizing to continuous timeline...');
    
    % Read spatial variables and time from NC file to ensure matching dimensions
    lat_g = ncread(grace_nc_file, 'lat');
    lon_g = ncread(grace_nc_file, 'lon');
    twsa = ncread(grace_nc_file, 'lwe_thickness');
    
    % The NC file has exactly the number of time elements as slices in twsa.
    % The units are typically 'days since 2002-01-01'.
    time_raw = ncread(grace_nc_file, 'time');
    
    % Convert to datetime using the known epoch
    % Try to read epoch from attributes if possible, else default to 2002-01-01
    try
        time_info = ncinfo(grace_nc_file, 'time');
        unit_attr = time_info.Attributes(strcmp({time_info.Attributes.Name}, 'units'));
        unit_str = unit_attr.Value;
        
        % Typical format: "days since 2002-01-01" or "days since 2002-01-01 00:00:00"
        tokens = regexp(unit_str, 'days since (\d{4}-\d{2}-\d{2})', 'tokens');
        if ~isempty(tokens)
            epoch = datetime(tokens{1}{1}, 'InputFormat', 'yyyy-MM-dd');
        else
            epoch = datetime(2002, 1, 1);
        end
    catch
        epoch = datetime(2002, 1, 1);
    end
    
    time_dates = epoch + days(time_raw);
    
    % Create continuous time vector (monthly step)
    start_date = dateshift(time_dates(1), 'start', 'month');
    end_date = dateshift(time_dates(end), 'start', 'month');
    
    continuous_dt = start_date : calmonths(1) : end_date;
    num_continuous = length(continuous_dt);
    
    % Convert to decimal years
    time_continuous = year(continuous_dt) + (month(continuous_dt) - 0.5) / 12;
    time_continuous = time_continuous'; % column vector
    
    % Initialize continuous data cube with NaNs
    [num_lon, num_lat, ~] = size(twsa);
    twsa_continuous = NaN(num_lon, num_lat, num_continuous);
    
    % Map available slices to continuous cube
    mapped_count = 0;
    for i = 1:length(time_dates)
        % Align raw date to start of the month for matching
        dt = dateshift(time_dates(i), 'start', 'month');
        
        % Find corresponding index in continuous timeline
        % (Tolerance check in case dates slightly differ)
        idx = find(year(dt) == year(continuous_dt) & month(dt) == month(continuous_dt), 1);
        
        if ~isempty(idx)
            twsa_continuous(:,:,idx) = twsa(:,:,i);
            mapped_count = mapped_count + 1;
        end
    end
    
    fprintf('  -> Mapped %d available slices to a %d-month continuous timeline.\n', mapped_count, num_continuous);
    fprintf('  -> %d months are missing and set to NaN.\n', num_continuous - mapped_count);
end

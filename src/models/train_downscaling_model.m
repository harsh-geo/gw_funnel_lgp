function [trained_dlnet, downscaled_twsa] = train_downscaling_model(dlnet, grace_grid, gldas_grid, ndvi_data, elev_data, slope_data, precip_data)
% TRAIN_DOWNSCALING_MODEL Custom training loop for the CAE downscaling model.
%
% Inputs:
%   dlnet      - Uninitialized dlnetwork object
%   grace_grid - Struct containing regridded coarse TWSA
%   gldas_grid - Struct containing regridded high-res GLDAS variables
%   ndvi_data  - MODIS NDVI array (optional)
%   elev_data  - SRTM Elevation array (optional)
%   slope_data - SRTM Slope array (optional)
%   precip_data- ERA5 Precipitation array (optional)
%
% Outputs:
%   trained_dlnet   - The trained dlnetwork
%   downscaled_twsa - The predicted high-resolution TWSA (Spatial 3D Matrix)

disp('  -> Preparing data for training...');

% Prepare dataset
% In this self-supervised setup, the input is a stack of spatial maps for a given time step
% We will format the data as (Height, Width, Channels, BatchSize) corresponding to 'SSCB' format

[H, W, num_time_steps] = size(grace_grid.twsa);

% Determine number of channels
num_channels = 1;
if ~isempty(ndvi_data), num_channels = num_channels + 1; end
if ~isempty(elev_data) && ~isempty(slope_data), num_channels = num_channels + 2; end
if ~isempty(precip_data), num_channels = num_channels + 1; end

% Stack inputs (Channel 1: GLDAS Total Water is baseline)
inputs = zeros(H, W, num_channels, num_time_steps, 'single');

if size(gldas_grid.total_water, 1) ~= H || size(gldas_grid.total_water, 2) ~= W || size(gldas_grid.total_water, 3) ~= num_time_steps
    gldas_tot = imresize3(double(gldas_grid.total_water), [H, W, num_time_steps]);
else
    gldas_tot = gldas_grid.total_water;
end
inputs(:,:,1,:) = single(gldas_tot);

idx = 2;
if ~isempty(ndvi_data)
    if size(ndvi_data, 1) ~= H || size(ndvi_data, 2) ~= W || size(ndvi_data, 3) ~= num_time_steps
        ndvi_data = imresize3(double(ndvi_data), [H, W, num_time_steps]);
    end
    inputs(:,:,idx,:) = single(ndvi_data);
    idx = idx + 1;
end

if ~isempty(elev_data) && ~isempty(slope_data)
    if size(elev_data, 1) ~= H || size(elev_data, 2) ~= W || size(elev_data, 3) ~= num_time_steps
        elev_data = imresize3(double(elev_data), [H, W, num_time_steps]);
    end
    if size(slope_data, 1) ~= H || size(slope_data, 2) ~= W || size(slope_data, 3) ~= num_time_steps
        slope_data = imresize3(double(slope_data), [H, W, num_time_steps]);
    end
    inputs(:,:,idx,:) = single(elev_data);
    inputs(:,:,idx+1,:) = single(slope_data);
    idx = idx + 2;
end

if ~isempty(precip_data)
    if size(precip_data, 1) ~= H || size(precip_data, 2) ~= W || size(precip_data, 3) ~= num_time_steps
        precip_data = imresize3(double(precip_data), [H, W, num_time_steps]);
    end
    inputs(:,:,idx,:) = single(precip_data);
end

% Normalize each channel to zero mean, unit variance
for c = 1:num_channels
    chan_data = inputs(:,:,c,:);
    mu = mean(chan_data(:), 'omitnan');
    sig = std(chan_data(:), 'omitnan');
    if sig == 0 || isnan(sig), sig = 1; end
    inputs(:,:,c,:) = (chan_data - mu) / sig;
end

inputs(isnan(inputs)) = 0; % FIX: Prevent NaNs from entering the network

% Targets (Coarse GRACE for mass conservation)
targets = zeros(H, W, 1, num_time_steps, 'single');
targets(:,:,1,:) = single(grace_grid.twsa);
targets(isnan(targets)) = 0; % FIX: Prevent NaNs in targets

% Convert to dlarrays with format 'SSCB' (Spatial, Spatial, Channel, Batch)
dlX = dlarray(inputs, 'SSCB');
dlY_coarse = dlarray(targets, 'SSCB');

% If using GPU
if canUseGPU
    disp('  -> GPU detected. Moving data to GPU...');
    dlX = gpuArray(dlX);
    dlY_coarse = gpuArray(dlY_coarse);
end

%% Training Parameters
%% Training Parameters
numEpochs = 50; 
miniBatchSize = 32; % Increased batch size for more representative gradients
initialLearnRate = 1e-3;

% Setup optimizer (Adam)
trailingAvg = [];
trailingAvgSq = [];

numIterationsPerEpoch = floor(num_time_steps / miniBatchSize);

disp('  -> Starting Custom Training Loop...');

% Initialize waitbar/plot or simple text output
figure('Name', 'CAE Training Progress');
lossLine = animatedline('Color', 'b');
xlabel('Iteration');
ylabel('Loss');
grid on;

iteration = 0;
best_loss = inf;
best_dlnet = dlnet;

for epoch = 1:numEpochs
    % Cosine annealing learning rate schedule
    lr_min = 1e-5;
    lr_max = initialLearnRate;
    currentLearnRate = lr_min + 0.5 * (lr_max - lr_min) * (1 + cos(pi * (epoch - 1) / numEpochs));

    % Shuffle data for each epoch
    idx = randperm(num_time_steps);

    for i = 1:numIterationsPerEpoch
        iteration = iteration + 1;

        % Get mini-batch
        batchIdx = idx((i-1)*miniBatchSize+1 : i*miniBatchSize);

        dlXBatch = dlX(:,:,:,batchIdx);
        dlYBatch = dlY_coarse(:,:,:,batchIdx);

        % Evaluate model gradients and loss using dlfeval
        % Extract just the GLDAS channel (assumed to be channel 1) for the structural loss
        dlGLDASBatch = dlXBatch(:,:,1,:);
        [loss, gradients] = dlfeval(@custom_loss_function, dlnet, dlXBatch, dlYBatch, dlGLDASBatch);

        % Update network parameters using Adam optimizer
        % Apply gradient clipping (use extractdata for norm calculation)
        gradients = dlupdate(@(g) g ./ max(1, norm(extractdata(g(:)))/1.0), gradients);
        [dlnet, trailingAvg, trailingAvgSq] = adamupdate(dlnet, gradients, ...
            trailingAvg, trailingAvgSq, iteration, currentLearnRate);

        % Record and plot loss
        lossValue = double(gather(extractdata(loss)));
        addpoints(lossLine, iteration, lossValue);
        drawnow limitrate;
    end
    
    if lossValue < best_loss
        best_loss = lossValue;
        best_dlnet = dlnet;
    end
    
    fprintf('Epoch %d/%d - Loss: %.4f\n', epoch, numEpochs, lossValue);
end

disp('  -> Training finished.');
trained_dlnet = best_dlnet;

%% Generate Final Downscaled Output
disp('  -> Generating downscaled TWSA predictions...');
dlY_pred = predict(trained_dlnet, dlX); % Forward pass without tracking gradients

% Crop dlY_pred to match the original input spatial dimensions
dlY_pred = dlY_pred(1:H, 1:W, :, :);

% Extract data and reshape to [H, W, Time]
downscaled_twsa = extractdata(dlY_pred);
downscaled_twsa = squeeze(downscaled_twsa);

if canUseGPU
    downscaled_twsa = gather(downscaled_twsa);
end

% Post-hoc scale calibration (Two-parameter linear calibration)
disp('  -> Applying two-parameter linear calibration to match GRACE mean and variance...');
grace_twsa = grace_grid.twsa;
grace_mean = mean(grace_twsa(:), 'omitnan');
grace_std  = std(grace_twsa(:),  'omitnan');
pred_mean  = mean(downscaled_twsa(:), 'omitnan');
pred_std   = std(downscaled_twsa(:),  'omitnan');

if pred_std > 1e-6
    downscaled_twsa = (downscaled_twsa - pred_mean) .* (grace_std / pred_std) + grace_mean;
else
    downscaled_twsa = downscaled_twsa - pred_mean + grace_mean;
end

end

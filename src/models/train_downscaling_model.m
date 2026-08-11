function [trained_dlnet, downscaled_twsa] = train_downscaling_model(dlnet, grace_grid, gldas_grid)
% TRAIN_DOWNSCALING_MODEL Custom training loop for the CAE downscaling model.
%
% Inputs:
%   dlnet      - Uninitialized dlnetwork object
%   grace_grid - Struct containing regridded coarse TWSA
%   gldas_grid - Struct containing regridded high-res GLDAS variables
%
% Outputs:
%   trained_dlnet   - The trained dlnetwork
%   downscaled_twsa - The predicted high-resolution TWSA (Spatial 3D Matrix)

disp('  -> Preparing data for training...');

% Prepare dataset
% In this self-supervised setup, the input is a stack of spatial maps for a given time step
% We will format the data as (Height, Width, Channels, BatchSize) corresponding to 'SSCB' format

[H, W, num_time_steps] = size(grace_grid.twsa);

% Stack inputs (e.g., Channel 1: GLDAS Total Water)
% Additional channels (like specific soil moisture layers or DEM) can be added here
inputs = zeros(H, W, 1, num_time_steps, 'single');
inputs(:,:,1,:) = single(gldas_grid.total_water);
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
numEpochs = 50; 
miniBatchSize = 12; % Adjust based on GPU memory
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

for epoch = 1:numEpochs
    % Shuffle data for each epoch
    idx = randperm(num_time_steps);

    for i = 1:numIterationsPerEpoch
        iteration = iteration + 1;

        % Get mini-batch
        batchIdx = idx((i-1)*miniBatchSize+1 : i*miniBatchSize);

        dlXBatch = dlX(:,:,:,batchIdx);
        dlYBatch = dlY_coarse(:,:,:,batchIdx);

        % Evaluate model gradients and loss using dlfeval
        % Note: In this simplified example, dlXBatch is used both as input and as
        % the structural guide (dlGLDAS) in the loss function.
        [loss, gradients] = dlfeval(@custom_loss_function, dlnet, dlXBatch, dlYBatch, dlXBatch);

        % Update network parameters using Adam optimizer
        [dlnet, trailingAvg, trailingAvgSq] = adamupdate(dlnet, gradients, ...
            trailingAvg, trailingAvgSq, iteration, initialLearnRate);

        % Record and plot loss
        lossValue = double(gather(extractdata(loss)));
        addpoints(lossLine, iteration, lossValue);
        drawnow limitrate;
    end
    fprintf('Epoch %d/%d - Loss: %.4f\n', epoch, numEpochs, lossValue);
end

disp('  -> Training finished.');
trained_dlnet = dlnet;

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
end

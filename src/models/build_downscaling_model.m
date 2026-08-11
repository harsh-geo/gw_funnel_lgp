function dlnet = build_downscaling_model(inputSize)
% BUILD_DOWNSCALING_MODEL Creates a Convolutional Autoencoder (CAE) architecture 
% for spatial downscaling of GRACE data using GLDAS structural guides.
%
% Inputs:
%   inputSize - [height, width, channels] corresponding to the spatial grid.
%               Channels usually include: Coarse TWSA, Soil Moisture, Canopy, SWE.
%
% Outputs:
%   dlnet - An uninitialized dlnetwork object representing the CAE.

    disp('  -> Building Convolutional Autoencoder (CAE) architecture...');
    
    layers = [
        % Input Layer
        imageInputLayer(inputSize, 'Name', 'input', 'Normalization', 'none')
        
        % --- ENCODER ---
        % Block 1
        convolution2dLayer(3, 32, 'Padding', 'same', 'Name', 'enc_conv1')
        batchNormalizationLayer('Name', 'enc_bn1')
        reluLayer('Name', 'enc_relu1')
        maxPooling2dLayer(2, 'Stride', 2, 'Padding', 'same', 'Name', 'enc_pool1')
        
        % Block 2
        convolution2dLayer(3, 64, 'Padding', 'same', 'Name', 'enc_conv2')
        batchNormalizationLayer('Name', 'enc_bn2')
        reluLayer('Name', 'enc_relu2')
        maxPooling2dLayer(2, 'Stride', 2, 'Padding', 'same', 'Name', 'enc_pool2')
        
        % Latent Space / Bottleneck
        convolution2dLayer(3, 128, 'Padding', 'same', 'Name', 'bottleneck_conv')
        batchNormalizationLayer('Name', 'bottleneck_bn')
        reluLayer('Name', 'bottleneck_relu')
        
        % --- DECODER ---
        % Block 1 (Upsampling)
        transposedConv2dLayer(2, 64, 'Stride', 2, 'Cropping', 'same', 'Name', 'dec_up1')
        batchNormalizationLayer('Name', 'dec_bn1')
        reluLayer('Name', 'dec_relu1')
        
        % Block 2 (Upsampling)
        transposedConv2dLayer(2, 32, 'Stride', 2, 'Cropping', 'same', 'Name', 'dec_up2')
        batchNormalizationLayer('Name', 'dec_bn2')
        reluLayer('Name', 'dec_relu2')
        
        % Output Layer (Reconstructed High-Res TWSA)
        % 1 channel for the downscaled EWH anomaly
        convolution2dLayer(3, 1, 'Padding', 'same', 'Name', 'output_conv')
        % Optional: Tanh or linear activation depending on data scaling
        % Since TWSA anomalies can be positive or negative, we keep it linear 
        % or use a specifically scaled Tanh if inputs are normalized strictly to [-1, 1].
    ];
    
    % Convert to dlnetwork for custom training loops
    lgraph = layerGraph(layers);
    dlnet = dlnetwork(lgraph);
    
    disp('  -> CAE Architecture successfully built.');
end

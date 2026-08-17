function [loss, gradients] = custom_loss_function(dlnet, dlX, dlY_coarse, dlGLDAS)
% CUSTOM_LOSS_FUNCTION Computes the customized loss for spatial downscaling.
% 
% Loss components:
% 1. Mass Conservation Loss: Compares spatially averaged downscaled pixels 
%    to the original coarse GRACE pixels.
% 2. Structural Similarity Loss (SSIM-inspired / Gradient Loss): Matches spatial 
%    gradients/features from fine-scale hydrological inputs (GLDAS) to the downscaled output.
%
% Inputs:
%   dlnet      - The dlnetwork (CAE)
%   dlX        - Input data (B, H, W, C), e.g. Coarse TWSA stacked with GLDAS vars
%   dlY_coarse - Ground truth coarse GRACE TWSA (B, H, W, 1) to conserve mass
%   dlGLDAS    - High-resolution hydrological variables for structural guidance (B, H, W, C)
%
% Outputs:
%   loss       - Scalar dlarray containing the combined loss
%   gradients  - Gradients of the loss with respect to the network learnables

    % Forward pass through the network
    dlY_pred = forward(dlnet, dlX); % Downscaled High-Res TWSA
    
    % Crop dlY_pred to match the exact spatial dimensions of the input.
    % Max pooling with 'same' padding followed by transposed convolution 
    % can result in an output slightly larger than the original uneven input dimensions.
    [H, W, ~, ~] = size(dlGLDAS);
    dlY_pred = dlY_pred(1:H, 1:W, :, :);
    
    %% 1. Mass Conservation Loss (Coarse-scale fidelity)
    % Average pooling with a stride matching the downscaling factor (e.g., 1 degree to 0.0625 degree = factor of 16)
    % Assuming we want to conserve mass over roughly 1 degree boxes
    poolSize = 16;
    % Since dlY_coarse might be interpolated, we simulate the "block average" of the high-res prediction
    dlY_pred_coarse = avgpool(dlY_pred, poolSize, 'Stride', poolSize, 'Padding', 'same');
    dlY_true_coarse = avgpool(dlY_coarse, poolSize, 'Stride', poolSize, 'Padding', 'same');
    
    loss_mass = mse(dlY_pred_coarse, dlY_true_coarse);
    
    %% 2. Structural/Gradient Loss (Fine-scale fidelity)
    % We want the spatial gradients (edges/patterns) of the predicted TWSA to 
    % correlate with the spatial gradients of the GLDAS total water.
    
    % Approximate spatial gradients using finite differences
    % Assuming dlGLDAS channel 1 is the total water equivalent
    dlGLDAS_tot = dlGLDAS(:,:,1,:); 
    
    % Gradient along X (Width -> Dimension 2)
    gradX_pred = dlY_pred(:,2:end,:,:) - dlY_pred(:,1:end-1,:,:);
    gradX_gldas = dlGLDAS_tot(:,2:end,:,:) - dlGLDAS_tot(:,1:end-1,:,:);
    
    % Gradient along Y (Height -> Dimension 1)
    gradY_pred = dlY_pred(2:end,:,:,:) - dlY_pred(1:end-1,:,:,:);
    gradY_gldas = dlGLDAS_tot(2:end,:,:,:) - dlGLDAS_tot(1:end-1,:,:,:);
    
    % We compute Mean Absolute Error (MAE) or L1 loss between gradients to enforce structural similarity
    % Note: A scaling factor might be needed depending on relative magnitudes
    loss_gradX = l1loss(gradX_pred, gradX_gldas);
    loss_gradY = l1loss(gradY_pred, gradY_gldas);
    
    loss_struct = loss_gradX + loss_gradY;
    
    %% 3. Global Amplitude/Mass Constraint (Basin-average level)
    % Enforce that the mean spatial prediction matches the mean spatial target per batch
    loss_amplitude = mse(mean(dlY_pred, [1, 2]), mean(dlY_coarse, [1, 2]));
    
    %% Combine Losses
    % Lambda weighting factors (hyperparameters to tune)
    lambda_struct = 0.1; 
    lambda_amp = 0.1;
    
    loss = loss_mass + lambda_struct * loss_struct + lambda_amp * loss_amplitude;
    
    %% Compute Gradients
    gradients = dlgradient(loss, dlnet.Learnables);
end

function l1 = l1loss(Y, T)
    l1 = mean(abs(Y - T), 'all');
end

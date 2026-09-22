function [loss, gradients] = custom_loss_function(dlnet, dlX, dlY_coarse, dlGLDAS)
% CUSTOM_LOSS_FUNCTION Computes the customized loss for spatial downscaling.
% 
% Physics-Informed Multi-Objective Loss Components:
% 1. Mass Conservation Loss: Compares spatially averaged downscaled pixels 
%    to the original coarse GRACE pixels.
% 2. Structural/Gradient Fidelity Loss: Matches horizontal and vertical 
%    spatial gradients between high-res predictors (GLDAS) and downscaled TWSA.
% 3. Physical Aquifer Bounds Constraint: Penalizes unphysical groundwater/TWS
%    anomalies exceeding regional storage thresholds (+-100 cm).
% 4. Global Basin Amplitude Constraint: Enforces that regional mean mass
%    anomaly per mini-batch strictly matches coarse GRACE mass anomaly.
%
% Inputs:
%   dlnet      - The dlnetwork (CAE)
%   dlX        - Input data (H, W, C, B)
%   dlY_coarse - Ground truth coarse GRACE TWSA (H, W, 1, B)
%   dlGLDAS    - High-resolution hydrological variables for structural guidance (H, W, C, B)
%
% Outputs:
%   loss       - Scalar dlarray containing the combined loss
%   gradients  - Gradients of the loss with respect to the network learnables

    % Forward pass through the network
    dlY_pred = forward(dlnet, dlX); % Downscaled High-Res TWSA
    
    % Crop dlY_pred to match the exact spatial dimensions of the input.
    [H, W, ~, ~] = size(dlGLDAS);
    dlY_pred = dlY_pred(1:H, 1:W, :, :);
    
    %% 1. Mass Conservation Loss (Coarse-scale fidelity)
    poolSize = 16;
    dlY_pred_coarse = avgpool(dlY_pred, poolSize, 'Stride', poolSize, 'Padding', 'same');
    dlY_true_coarse = avgpool(dlY_coarse, poolSize, 'Stride', poolSize, 'Padding', 'same');
    
    loss_mass = mse(dlY_pred_coarse, dlY_true_coarse);
    
    %% 2. Structural/Gradient Loss (Fine-scale texture and river channel fidelity)
    dlGLDAS_tot = dlGLDAS(:,:,1,:); 
    
    % Gradient along Width (Dimension 2)
    gradX_pred  = dlY_pred(:,2:end,:,:) - dlY_pred(:,1:end-1,:,:);
    gradX_gldas = dlGLDAS_tot(:,2:end,:,:) - dlGLDAS_tot(:,1:end-1,:,:);
    
    % Gradient along Height (Dimension 1)
    gradY_pred  = dlY_pred(2:end,:,:,:) - dlY_pred(1:end-1,:,:,:);
    gradY_gldas = dlGLDAS_tot(2:end,:,:,:) - dlGLDAS_tot(1:end-1,:,:,:);
    
    loss_gradX = l1loss(gradX_pred, gradX_gldas);
    loss_gradY = l1loss(gradY_pred, gradY_gldas);
    loss_struct = loss_gradX + loss_gradY;
    
    %% 3. Physical Aquifer Bounds Constraint
    % Unconfined alluvial aquifers in Lower Ganga Basin have maximum physical
    % seasonal TWSA bounds within [-100 cm, +100 cm].
    % Penalize unphysical spikes using a smooth soft barrier (quadratic penalty above 100 cm).
    max_physical_bound = 100.0;
    loss_bounds = mean(relu(abs(dlY_pred) - max_physical_bound).^2, 'all');
    
    %% 4. Global Basin Amplitude Constraint
    loss_amplitude = mse(mean(dlY_pred, [1, 2]), mean(dlY_coarse, [1, 2]));
    
    %% 5. Combine Losses with Physics-Informed Weights
    lambda_struct = 0.15; 
    lambda_amp    = 0.10;
    lambda_bounds = 0.05;
    
    loss = loss_mass + lambda_struct * loss_struct + lambda_amp * loss_amplitude + lambda_bounds * loss_bounds;
    
    %% Compute Gradients
    gradients = dlgradient(loss, dlnet.Learnables);
end

function l1 = l1loss(Y, T)
    l1 = mean(abs(Y - T), 'all');
end

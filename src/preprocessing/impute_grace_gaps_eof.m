function [grace_grid] = impute_grace_gaps_eof(grace_grid, num_eofs)
% IMPUTE_GRACE_GAPS_EOF Fills missing months in the GRACE TWSA dataset
% using an Iterative Empirical Orthogonal Function (EOF) Reconstruction (DINEOF approach).
%
% Inputs:
%   grace_grid - Struct containing regridded coarse TWSA with NaNs
%   num_eofs   - Number of EOFs (principal components) to retain for reconstruction
%
% Outputs:
%   grace_grid - Struct with the 'twsa' field having missing data filled.

    if nargin < 2
        num_eofs = 10; % Default to 10 EOFs if not specified
    end

    disp('  -> Running Iterative EOF Reconstruction to fill missing GRACE months...');
    
    twsa = grace_grid.twsa;
    [H, W, T] = size(twsa);
    
    % Reshape to 2D matrix [Space, Time]
    twsa_2d = reshape(twsa, H*W, T);
    
    % Identify valid spatial pixels (pixels that are not ALWAYS NaN)
    % Some pixels might be consistently NaN (e.g., ocean mask)
    valid_pixels = find(~all(isnan(twsa_2d), 2));
    
    if isempty(valid_pixels)
        warning('No valid data found to impute.');
        return;
    end
    
    Y = twsa_2d(valid_pixels, :);
    
    % Identify missing data mask
    missing_mask = isnan(Y);
    num_missing = sum(missing_mask(:));
    
    fprintf('  -> Found %d missing observations across %d valid pixels.\n', num_missing, length(valid_pixels));
    if num_missing == 0
        disp('  -> No missing data to fill.');
        return;
    end
    
    % Initialize missing values with the temporal mean of each pixel
    Y_filled = Y;
    pixel_means = mean(Y, 2, 'omitnan');
    for i = 1:length(valid_pixels)
        Y_filled(i, missing_mask(i,:)) = pixel_means(i);
    end
    
    % Ensure no NaNs remain after mean initialization (in case a pixel has NO data)
    % If a pixel has no data, we set its mean to 0 to avoid svd crashing
    Y_filled(isnan(Y_filled)) = 0; 
    
    % Iterative EOF Reconstruction
    max_iter = 100;
    tol = 1e-3;
    
    fprintf('  -> Iterating (Max Iters: %d, Target Tolerance: %.1e, EOFs: %d)...\n', max_iter, tol, num_eofs);
    
    for iter = 1:max_iter
        Y_old = Y_filled(missing_mask);
        
        % Remove temporal mean
        mu = mean(Y_filled, 2);
        Y_c = Y_filled - mu;
        
        % Perform SVD (econ mode for speed)
        [U, S, V] = svd(Y_c, 'econ');
        
        % Truncate to top 'num_eofs' components
        k = min(num_eofs, size(U, 2));
        U_k = U(:, 1:k);
        S_k = S(1:k, 1:k);
        V_k = V(:, 1:k);
        
        % Reconstruct data
        Y_rec = U_k * S_k * V_k' + mu;
        
        % Update ONLY the missing values in the filled matrix
        Y_filled(missing_mask) = Y_rec(missing_mask);
        
        % Check convergence based on the change in imputed values
        rmse_change = sqrt(mean((Y_filled(missing_mask) - Y_old).^2));
        
        if rmse_change < tol
            fprintf('  -> Converged at iteration %d with RMSE change %.2e\n', iter, rmse_change);
            break;
        end
        
        if mod(iter, 10) == 0
            fprintf('     Iter %d | RMSE change: %.2e\n', iter, rmse_change);
        end
    end
    
    if iter == max_iter
        warning('EOF reconstruction reached maximum iterations without fully converging.');
    end
    
    % Place the filled data back into the full 2D matrix
    twsa_2d(valid_pixels, :) = Y_filled;
    
    % Reshape back to 3D spatial cube
    grace_grid.twsa = reshape(twsa_2d, H, W, T);
    
    disp('  -> GRACE gap imputation complete.');
end

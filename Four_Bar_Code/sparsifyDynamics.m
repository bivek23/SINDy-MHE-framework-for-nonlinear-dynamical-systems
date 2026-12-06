function Xi = sparsifyDynamics(Theta, dXdt, lambda, n_iter)
% SPARSIFYDYNAMICS Sequential Thresholded Least Squares (STLS) for SINDy
%
% Inputs:
%   Theta  - Library matrix [N x M]
%   dXdt   - Derivative data [N x P] (can be single column or multiple)
%   lambda - Sparsification threshold (scalar or [P x 1] vector)
%   n_iter - Number of iterations
%
% Output:
%   Xi - Sparse coefficients [M x P]

    [N, M] = size(Theta);
    
    % Handle both single column and multi-column dXdt
    if isvector(dXdt)
        dXdt = dXdt(:);  % Ensure column vector
    end
    P = size(dXdt, 2);  % Number of output states
    
    % Handle scalar lambda (apply same to all states)
    if isscalar(lambda)
        lambda = lambda * ones(P, 1);
    end
    
    % Initial least squares solution
    Xi = Theta \ dXdt;
    
    % Iterative thresholding
    for iter = 1:n_iter
        for ind = 1:P
            % Find small coefficients below threshold
            smallinds = abs(Xi(:, ind)) < lambda(ind);
            
            % Set small coefficients to zero
            Xi(smallinds, ind) = 0;
            
            % Find remaining large coefficients
            biginds = ~smallinds;
            
            % Re-solve least squares for non-zero terms only
            if any(biginds)
                Xi(biginds, ind) = Theta(:, biginds) \ dXdt(:, ind);
            end
        end
    end
end
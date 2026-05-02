function [rank_vec, info] = pagerank_power(A, alpha, tol, maxIter)
% PAGERANK_POWER  Power iteration PageRank on sparse adjacency matrix A.
%
%   A(i,j) = weight of edge i -> j
%   alpha   = damping factor (default 0.85)
%   tol     = L1 convergence tolerance (default 1e-8)
%   maxIter = max iterations (default 500)
%
%   Power Method finds dominant eigenvector of Google matrix.
%
%   Iteration: r = alpha * M * r + alpha * (dangling_mass/n) * e + (1-alpha)/n * e
%   where M is the sparse column-stochastic matrix (dangling nodes excluded).

    if nargin < 2 || isempty(alpha),   alpha   = 0.85; end
    if nargin < 3 || isempty(tol),     tol     = 1e-8; end
    if nargin < 4 || isempty(maxIter), maxIter = 500;  end

    t_start = tic;
    n = size(A, 1);

    % Build sparse column-stochastic M (vectorized — no for loop)
    out_deg  = full(sum(A, 2));           % out-degree of each node
    dangling = (out_deg == 0);            % dangling node mask
    safe_deg = out_deg;
    safe_deg(dangling) = 1;               % avoid divide-by-zero

    % Row-normalize A, then transpose → column-stochastic M
    d_inv = 1 ./ safe_deg;
    D_inv = spdiags(d_inv, 0, n, n);
    M = (D_inv * A)';                     % M is sparse, n x n
    % Dangling columns of M are all-zero; their mass is redistributed below.

    teleport_val = (1 - alpha) / n;       % scalar (uniform teleport)
    rank_vec     = ones(n, 1) / n;

    error_history = zeros(maxIter, 1);
    converged = false;

    for k = 1:maxIter
        r_old = rank_vec;

        % Dangling node mass redistributed uniformly
        dangling_mass = sum(r_old(dangling));

        rank_vec = alpha * (M * r_old) ...
                 + alpha * (dangling_mass / n) * ones(n, 1) ...
                 + teleport_val * ones(n, 1);

        rank_vec = rank_vec / sum(rank_vec);  % keep normalized

        err = norm(rank_vec - r_old, 1);
        error_history(k) = err;

        if err < tol
            converged = true;
            error_history = error_history(1:k);
            break
        end
    end

    if ~converged
        error_history = error_history(1:k);
    end

    % Spectral gap estimate from convergence ratios
    if length(error_history) >= 3
        ratios = error_history(2:end) ./ error_history(1:end-1);
        valid  = isfinite(ratios) & ratios > 0 & ratios < 1;
        if any(valid)
            lambda2_est = median(ratios(valid));
        else
            lambda2_est = NaN;
        end
    else
        lambda2_est = NaN;
    end

    info.iters         = k;
    info.converged     = converged;
    info.error_history = error_history;
    info.lambda2_est   = lambda2_est;
    info.time_sec      = toc(t_start);
end

function [rank_vec, info] = pagerank_seidel(A, alpha, tol, maxIter)
% PAGERANK_SEIDEL  Solve PageRank as linear system using Gauss-Seidel.
%
%   PageRank linear system:  (I - alpha * M) r = (1-alpha)/n * e
%   where M is the sparse column-stochastic transition matrix.
%
%   Gauss-Seidel iterative solver for Ax = b.
%   Matrix form (vectorized):
%     Split B = (D + L) + U
%     Each iteration: x^{k+1} = (D+L) \ (c - U * x^k)
%     MATLAB \ performs efficient sparse forward substitution.

    if nargin < 2 || isempty(alpha),   alpha   = 0.85; end
    if nargin < 3 || isempty(tol),     tol     = 1e-8; end
    if nargin < 4 || isempty(maxIter), maxIter = 500;  end

    t_start = tic;
    n = size(A, 1);

    % Build sparse column-stochastic M (vectorized)
    out_deg  = full(sum(A, 2));
    dangling = (out_deg == 0);
    safe_deg = out_deg;
    safe_deg(dangling) = 1;
    d_inv = 1 ./ safe_deg;
    D_inv = spdiags(d_inv, 0, n, n);
    M = (D_inv * A)';     % sparse column-stochastic, dangling cols = 0

    % Linear system: B * r = c
    % B = I - alpha * M   (sparse)
    % c = (1-alpha)/n * ones(n,1)
    B = speye(n) - alpha * M;
    c = ((1 - alpha) / n) * ones(n, 1);

    % Gauss-Seidel split: B = (D+L) + U
    DL = tril(B);          % lower triangular part (including diagonal)
    U  = triu(B, 1);       % strictly upper triangular

    x = ones(n, 1) / n;
    error_history = zeros(maxIter, 1);
    converged = false;

    for k = 1:maxIter
        x_old = x;

        % Vectorized Gauss-Seidel step: forward substitution
        x = DL \ (c - U * x_old);

        x = max(x, 0);
        s = sum(x);
        if s > 0, x = x / s; end

        err = norm(x - x_old, 1);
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

    rank_vec = x;
    info.iters         = k;
    info.converged     = converged;
    info.error_history = error_history;
    info.time_sec      = toc(t_start);
end

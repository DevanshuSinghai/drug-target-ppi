function alpha_sweep(A, out_dir)
% ALPHA_SWEEP  Study how damping factor alpha affects PageRank convergence.
%
%   convergence rate is a nonlinear function of alpha.
%   The theoretical convergence factor = alpha * |lambda_2(P)|
%   where |lambda_2| < 1 for connected graphs.
%
%   Plots:
%   1. Iterations-to-convergence vs alpha
%   2. Convergence curves for 3 selected alpha values

    if nargin < 2, out_dir = 'figures'; end

    alphas = 0.50 : 0.05 : 0.95;
    iter_counts = zeros(size(alphas));
    tol = 1e-8;

    fprintf('Running alpha sweep...\n');
    for i = 1:length(alphas)
        [~, info] = pagerank_power(A, alphas(i), tol, 1000);
        iter_counts(i) = info.iters;
        fprintf('  alpha=%.2f -> %d iters\n', alphas(i), info.iters);
    end

    % Plot 1: iterations vs alpha
    fig1 = figure('Visible', 'off');
    plot(alphas, iter_counts, 'b-o', 'LineWidth', 2, 'MarkerFaceColor', 'b');
    xlabel('Damping Factor \alpha');
    ylabel('Iterations to Convergence');
    title('Effect of Damping Factor on PageRank Convergence');
    grid on;
    exportgraphics(fig1, fullfile(out_dir, 'alpha_vs_iterations.png'), 'Resolution', 300);
    fprintf('Saved: alpha_vs_iterations.png\n');

    % Plot 2: convergence curves for alpha = 0.5, 0.75, 0.85, 0.95
    selected = [0.50, 0.75, 0.85, 0.95];
    colors = lines(length(selected));
    fig2 = figure('Visible', 'off');
    hold on;
    legend_entries = {};
    for i = 1:length(selected)
        [~, info] = pagerank_power(A, selected(i), tol, 1000);
        semilogy(1:length(info.error_history), info.error_history, ...
            'Color', colors(i,:), 'LineWidth', 2);
        legend_entries{end+1} = sprintf('\\alpha = %.2f', selected(i));
    end
    hold off;
    xlabel('Iteration');
    ylabel('L1 Error (log scale)');
    title('Convergence Curves for Different \alpha Values');
    legend(legend_entries, 'Location', 'northeast');
    grid on;
    exportgraphics(fig2, fullfile(out_dir, 'convergence_curves.png'), 'Resolution', 300);
    fprintf('Saved: convergence_curves.png\n');

    % Find alpha with minimum iterations
    [min_iters, min_idx] = min(iter_counts);
    fprintf('\nFastest convergence: alpha=%.2f -> %d iters\n', alphas(min_idx), min_iters);
end

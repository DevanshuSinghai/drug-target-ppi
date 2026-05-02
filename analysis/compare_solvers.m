function compare_solvers(A, protein_names, out_dir)
% COMPARE_SOLVERS  Compare Power Method vs Gauss-Seidel for PageRank.
%
%   Same result from two different numerical approaches proves correctness.
%   Power Method: eigenvector formulation
%   Gauss-Seidel: linear system formulation

    if nargin < 3, out_dir = 'figures'; end

    alpha = 0.85;
    tol   = 1e-8;

    fprintf('\n=== SOLVER COMPARISON ===\n');

    fprintf('Running Power Method...\n');
    [r_power, info_power] = pagerank_power(A, alpha, tol, 500);
    fprintf('  Converged: %d | Iters: %d | Time: %.2fs\n', ...
        info_power.converged, info_power.iters, info_power.time_sec);

    fprintf('Running Gauss-Seidel (capped at 200 iters for large network)...\n');
    [r_seidel, info_seidel] = pagerank_seidel(A, alpha, tol, 200);
    fprintf('  Converged: %d | Iters: %d | Time: %.2fs\n', ...
        info_seidel.converged, info_seidel.iters, info_seidel.time_sec);

    % Agreement between solvers
    l1_diff = norm(r_power - r_seidel, 1);
    [~, pr_idx]  = sort(r_power,  'descend');
    [~, gs_idx]  = sort(r_seidel, 'descend');
    top10_power  = pr_idx(1:10);
    top10_seidel = gs_idx(1:10);
    jaccard = length(intersect(top10_power, top10_seidel)) / ...
              length(union(top10_power, top10_seidel));

    fprintf('\n--- Agreement Metrics ---\n');
    fprintf('L1 difference between rank vectors : %.2e\n', l1_diff);
    fprintf('Top-10 hub Jaccard similarity      : %.2f\n', jaccard);

    % Convergence comparison plot
    fig = figure('Visible', 'off');
    semilogy(1:length(info_power.error_history),  info_power.error_history,  'b-', 'LineWidth', 2);
    hold on;
    semilogy(1:length(info_seidel.error_history), info_seidel.error_history, 'r--', 'LineWidth', 2);
    hold off;
    xlabel('Iteration');
    ylabel('L1 Error (log scale)');
    title('Convergence: Power Method vs Gauss-Seidel');
    legend('Power Method', 'Gauss-Seidel', 'Location', 'northeast');
    grid on;
    exportgraphics(fig, fullfile(out_dir, 'solver_comparison.png'), 'Resolution', 300);
    fprintf('Saved: solver_comparison.png\n');

    % Print top-10 from both solvers side by side
    fprintf('\n--- Top 10 Hub Proteins: Both Solvers ---\n');
    fprintf('%-5s %-22s %-22s\n', 'Rank', 'Power Method', 'Gauss-Seidel');
    fprintf('%s\n', repmat('-', 1, 52));
    for i = 1:10
        fprintf('%-5d %-22s %-22s\n', i, protein_names{top10_power(i)}, protein_names{top10_seidel(i)});
    end
end

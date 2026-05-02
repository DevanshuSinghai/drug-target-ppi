%% RUN_PROJECT.m
% Master script for: Drug Target Discovery via PageRank on PPI Networks
% Numerical Methods Semester Project
%
% Prerequisites:
%   1. Run preprocessing/string_preprocess.py first to generate:
%        data/edges_filtered.csv
%        data/protein_names.txt
%   2. Then run this script in MATLAB.

clc; clear; close all;

% Add paths
addpath('solvers');
addpath('analysis');

DATA_DIR    = 'data';
FIG_DIR     = 'figures';
RESULT_DIR  = 'results';

%% =====================================================================
%  STEP 1: Load preprocessed data
%% =====================================================================
fprintf('=== STEP 1: Loading Data ===\n');

mat_file = fullfile(DATA_DIR, 'ppi_network.mat');

if exist(mat_file, 'file')
    fprintf('Loading cached .mat file...\n');
    load(mat_file, 'A', 'protein_names', 'n', 'n_edges');
else
    fprintf('Reading edges_filtered.csv...\n');
    t = readtable(fullfile(DATA_DIR, 'edges_filtered.csv'));

    p1  = t.protein1_idx;
    p2  = t.protein2_idx;
    scores = t.score;
    n_edges = height(t);

    n = max([p1; p2]);
    fprintf('Building %d x %d sparse adjacency matrix (%d edges)...\n', n, n, n_edges);

    % Weighted adjacency matrix (score as weight, normalized to 0-1)
    A = sparse(p1, p2, double(scores)/1000, n, n);
    % Make undirected (STRING is undirected by default)
    A = max(A, A');

    % Load protein names
    fid = fopen(fullfile(DATA_DIR, 'protein_names.txt'), 'r');
    protein_names = textscan(fid, '%s', 'Delimiter', '\n');
    fclose(fid);
    protein_names = protein_names{1};

    fprintf('Saving .mat cache...\n');
    save(mat_file, 'A', 'protein_names', 'n', 'n_edges', '-v7.3');
end

fprintf('Network: %d proteins, %d interactions\n\n', n, n_edges);

%% =====================================================================
%  STEP 2: Run PageRank
%% =====================================================================
fprintf('=== STEP 2: PageRank via Power Method===\n');

alpha = 0.85;
[rank_vec, info_power] = pagerank_power(A, alpha, 1e-8, 500);

fprintf('Converged: %d\n', info_power.converged);
fprintf('Iterations: %d\n', info_power.iters);
fprintf('Final L1 error: %.2e\n', info_power.error_history(end));
fprintf('Spectral gap (lambda2 est): %.4f\n', info_power.lambda2_est);
fprintf('Time: %.2f seconds\n\n', info_power.time_sec);

% Save convergence plot
fig_conv = figure('Visible', 'off');
semilogy(1:length(info_power.error_history), info_power.error_history, 'b-', 'LineWidth', 2);
xlabel('Iteration'); ylabel('L1 Error (log scale)');
title('Power Method Convergence — Human PPI Network');
grid on;
exportgraphics(fig_conv, fullfile(FIG_DIR, 'power_convergence.png'), 'Resolution', 300);
fprintf('Saved: power_convergence.png\n\n');

%% =====================================================================
%  STEP 3: Validate results — top hub proteins
%% =====================================================================
fprintf('=== STEP 3: Top Hub Proteins (Validation) ===\n');
validate_results(rank_vec, protein_names, FIG_DIR);

%% =====================================================================
%  STEP 4: Compare solvers (Power Method vs Gauss-Seidel)
%% =====================================================================
fprintf('\n=== STEP 4: Solver Comparison ===\n');
compare_solvers(A, protein_names, FIG_DIR);

%% =====================================================================
%  STEP 5: Alpha sweep — convergence vs damping factor
%% =====================================================================
fprintf('\n=== STEP 5: Alpha Sweep (Convergence Analysis) ===\n');
alpha_sweep(A, FIG_DIR);

%% =====================================================================
%  STEP 6: Degree vs PageRank comparison
%% =====================================================================
fprintf('\n=== STEP 6: Degree Centrality vs PageRank ===\n');

degree = full(sum(A > 0, 2));   % number of interaction partners
[~, deg_idx] = sort(degree, 'descend');
[~, pr_idx]  = sort(rank_vec, 'descend');

top20_deg = deg_idx(1:20);
top20_pr  = pr_idx(1:20);
jaccard_top20 = length(intersect(top20_deg, top20_pr)) / ...
                length(union(top20_deg, top20_pr));

fprintf('Top-20 Jaccard (Degree vs PageRank): %.2f\n', jaccard_top20);
fprintf('Overlap = %.0f%% — PageRank captures hub structure degree cannot.\n', jaccard_top20*100);

% Scatter plot: degree vs PageRank
fig_scatter = figure('Visible', 'off');
scatter(degree, rank_vec, 5, [0.3 0.3 0.8], 'filled', 'MarkerFaceAlpha', 0.3);
xlabel('Degree (number of interactions)');
ylabel('PageRank Score');
title('Degree vs PageRank — Human PPI Network');
grid on;
exportgraphics(fig_scatter, fullfile(FIG_DIR, 'degree_vs_pagerank.png'), 'Resolution', 300);
fprintf('Saved: degree_vs_pagerank.png\n');

%% =====================================================================
%  Done
%% =====================================================================
fprintf('\n=== PROJECT COMPLETE ===\n');
fprintf('Figures saved to: %s/\n', FIG_DIR);
fprintf('Results saved to: %s/\n', RESULT_DIR);

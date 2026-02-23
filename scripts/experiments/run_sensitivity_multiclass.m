% run_sensitivity_multiclass.m
% =========================================================================
% SENSITIVITY ANALYSIS: Multi-class parameter robustness study
% =========================================================================
%
% Extends the sensitivity analysis from DTLZ1 (M=3) to 4 additional
% problem classes covering different Pareto front geometries:
%
%   1. DTLZ2 (M=2) - Regular spherical front, bi-objective
%   2. WFG4  (M=2) - Multimodal, concave front
%   3. DTLZ7 (M=3) - Disconnected front (documented failure case)
%   4. MaF1  (M=3) - Many-objective, inverted DTLZ1
%
% Protocol (same as original sensitivity study):
%   - Grid: 9 R values x 10 C values = 90 configurations
%   - 30 independent runs per configuration
%   - 25,000 max FE, N=100 (AR mode)
%   - Metric: IGD
%
% Data quality measures:
%   - Per-run error tracking via cell array (parfor-safe)
%   - Post-parfor file count validation
%   - Full session log via diary
%   - No external toolbox dependencies (combvec replaced with meshgrid)
%
% Usage:
%   matlab -nodisplay -r "run('/home/pedro/desenvolvimento/ivfspea2/scripts/experiments/run_sensitivity_multiclass.m')"
%
% =========================================================================

%% Absolute paths (immune to platemo cwd changes)
PROJECT_ROOT = '/home/pedro/desenvolvimento/ivfspea2';
PLATEMO_DIR  = fullfile(PROJECT_ROOT, 'src', 'matlab', 'lib', 'PlatEMO');
PLATEMO_DATA = fullfile(PLATEMO_DIR, 'Data');

%% Persistent logging
log_dir = fullfile(PROJECT_ROOT, 'logs');
if ~isfolder(log_dir), mkdir(log_dir); end
log_file = fullfile(log_dir, sprintf('sensitivity_%s.log', datestr(now, 'yyyymmdd_HHMMSS')));
diary(log_file);
fprintf('=== Log started: %s ===\n', datestr(now));
fprintf('MATLAB: %s\n', version);
fprintf('Log file: %s\n\n', log_file);

%% Setup paths
addpath(genpath(PLATEMO_DIR));
addpath(fullfile(PROJECT_ROOT, 'src', 'matlab', 'ivf_spea2'));

%% Experimental configuration
num_runs = 30;
maxFE    = 25000;
N_pop    = 100;

% Parameter grid (same as original study)
R_values = [0, 0.050, 0.075, 0.100, 0.125, 0.150, 0.200, 0.250, 0.300];
C_values = [0.05, 0.07, 0.11, 0.16, 0.21, 0.27, 0.32, 0.42, 0.53, 0.64];

% Fixed IVF parameters (AR mode)
M_val           = 0;
V_val           = 0;
Cycles_val      = 3;
S_val           = 1;
N_Offspring_val = 1;
EARN_val        = 0;
N_Obj_Limit_val = 0;

% Problem instances for multi-class sensitivity
problems = {
    @DTLZ2, 2, 'DTLZ2_M2';   % Regular spherical, bi-objective
    @WFG4,  2, 'WFG4_M2';    % Multimodal, concave
    @DTLZ7, 3, 'DTLZ7_M3';   % Disconnected front
    @MaF1,  3, 'MaF1_M3';    % Many-objective, inverted
};

%% Output directory (absolute path)
output_base = fullfile(PROJECT_ROOT, 'data', 'sensitivity_multiclass');
if ~isfolder(output_base), mkdir(output_base); end

%% Initialize parallel pool
if isempty(gcp('nocreate'))
    parpool('local');
end
pool = gcp;
fprintf('Parallel pool: %d workers\n\n', pool.NumWorkers);

%% Generate parameter combinations (no combvec dependency)
[R_grid, C_grid] = meshgrid(R_values, C_values);
param_combinations = [R_grid(:), C_grid(:)];  % Nx2: [R, C]
num_combos = size(param_combinations, 1);

total_runs = size(problems, 1) * num_combos * num_runs;
fprintf('=== MULTI-CLASS SENSITIVITY ANALYSIS ===\n');
fprintf('Problems: %d | Param combos: %d (9R x 10C) | Runs/combo: %d | Total: %d runs\n', ...
    size(problems, 1), num_combos, num_runs, total_runs);
fprintf('=========================================\n\n');

%% Run experiments
global_errors = 0;

for p = 1:size(problems, 1)
    prob_func  = problems{p, 1};
    prob_M     = problems{p, 2};
    prob_label = problems{p, 3};
    prob_name  = func2str(prob_func);

    fprintf('--- Problem: %s (M=%d) - %d parameter combinations @ %s ---\n', ...
        prob_name, prob_M, num_combos, datestr(now, 'HH:MM:SS'));
    problem_t0 = tic;
    combo_done = 0;
    combo_skip = 0;

    for combo_idx = 1:num_combos
        R_val = param_combinations(combo_idx, 1);
        C_val = param_combinations(combo_idx, 2);

        % Result folder name (consistent format for analysis scripts)
        folder_name = sprintf('IVFSPEA2_R%.4f_C%.4f_%s', R_val, C_val, prob_label);
        result_folder = fullfile(output_base, folder_name);

        % Skip if completed
        if isfolder(result_folder)
            existing = dir(fullfile(result_folder, '*.mat'));
            if length(existing) >= num_runs
                combo_skip = combo_skip + 1;
                continue;
            end
        end

        fprintf('[RUN] R=%.3f C=%.2f %s (%d/%d) @ %s\n', ...
            R_val, C_val, prob_label, combo_idx, num_combos, datestr(now, 'HH:MM:SS'));
        tic;

        run_errors = cell(1, num_runs);
        parfor run = 1:num_runs
            try
                platemo('algorithm', {@IVFSPEA2, C_val, R_val, M_val, V_val, ...
                                      Cycles_val, S_val, N_Offspring_val, ...
                                      EARN_val, N_Obj_Limit_val}, ...
                        'problem', prob_func, ...
                        'N', N_pop, ...
                        'M', prob_M, ...
                        'maxFE', maxFE, ...
                        'save', 1, ...
                        'run', run, ...
                        'metName', {'IGD'});
                run_errors{run} = '';
            catch ME
                run_errors{run} = sprintf('run %d: %s', run, ME.message);
            end
        end
        elapsed = toc;

        % Report errors
        failed_idx = find(~cellfun(@isempty, run_errors));
        if ~isempty(failed_idx)
            fprintf('[WARN] %d/%d runs FAILED for R=%.3f C=%.2f\n', ...
                length(failed_idx), num_runs, R_val, C_val);
            for fi = 1:min(3, length(failed_idx))
                fprintf('  %s\n', run_errors{failed_idx(fi)});
            end
            global_errors = global_errors + length(failed_idx);
        end

        % Move results
        default_folder = fullfile(PLATEMO_DATA, 'IVFSPEA2');
        if isfolder(default_folder)
            if ~isfolder(result_folder), mkdir(result_folder); end
            movefile(fullfile(default_folder, '*'), result_folder);
            rmdir(default_folder, 's');
        end

        % Validate
        actual_files = dir(fullfile(result_folder, '*.mat'));
        n_actual = length(actual_files);
        if n_actual < num_runs
            fprintf('[WARN] R=%.3f C=%.2f: %d/%d files (INCOMPLETE)\n', ...
                R_val, C_val, n_actual, num_runs);
        end
        combo_done = combo_done + 1;
    end

    problem_elapsed = toc(problem_t0);
    fprintf('--- Completed: %s - %d new, %d skipped - %.1f min ---\n\n', ...
        prob_label, combo_done, combo_skip, problem_elapsed / 60);
end

%% Summary
fprintf('\n=== SENSITIVITY ANALYSIS COMPLETE @ %s ===\n', datestr(now));
fprintf('Results saved in: %s\n', output_base);
if global_errors > 0
    fprintf('[ATTENTION] %d total run errors detected.\n', global_errors);
else
    fprintf('All runs completed successfully.\n');
end

% Verify completeness per problem
fprintf('\n--- Completeness Check ---\n');
for p = 1:size(problems, 1)
    prob_label = problems{p, 3};
    ok = 0; incomplete = 0; missing = 0;
    for combo_idx = 1:num_combos
        R_val = param_combinations(combo_idx, 1);
        C_val = param_combinations(combo_idx, 2);
        folder_name = sprintf('IVFSPEA2_R%.4f_C%.4f_%s', R_val, C_val, prob_label);
        folder_path = fullfile(output_base, folder_name);
        if isfolder(folder_path)
            n = length(dir(fullfile(folder_path, '*.mat')));
            if n >= num_runs
                ok = ok + 1;
            else
                incomplete = incomplete + 1;
            end
        else
            missing = missing + 1;
        end
    end
    fprintf('  %s: %d/%d OK, %d incomplete, %d missing\n', ...
        prob_label, ok, num_combos, incomplete, missing);
end

%% Cleanup
diary off;
delete(gcp('nocreate'));

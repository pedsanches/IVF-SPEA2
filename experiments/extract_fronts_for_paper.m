%% extract_fronts_for_paper.m
% Extract final-population objective vectors from PlatEMO .mat runs
% for Pareto-front visualizations in the paper.
%
% Selected cases:
%   1) DTLZ2, M=2  (success pattern)
%   2) WFG2,  M=3  (failure pattern)
%   3) RWMOP9, M=2 (engineering case, multi-algorithm)
%
% Output CSVs:
%   data/processed/fronts/
%
% Usage from project root:
%   matlab -batch "run('experiments/extract_fronts_for_paper.m')"

fprintf('=== Extracting Pareto fronts for paper figures ===\n');

script_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(script_dir);

platemo_root = fullfile(project_root, 'src', 'matlab', 'lib', 'PlatEMO');
addpath(genpath(platemo_root));

outdir = fullfile(project_root, 'data', 'processed', 'fronts');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

data_root = fullfile(platemo_root, 'Data');
eng_root = fullfile(project_root, 'data', 'engineering_suite');

ivf_dir = local_pick_ivf_dir(data_root);
fprintf('Using IVF data folder: %s\n', ivf_dir);

%% =====================================================================
%% 1) DTLZ2, M=2 (synthetic success case)
%% =====================================================================
fprintf('\n--- DTLZ2 M=2 ---\n');

ivf_paths = local_list_files(ivf_dir, '*DTLZ2_M2_D11_30*.mat');
fprintf('  IVF files found: %d\n', numel(ivf_paths));

if isempty(ivf_paths)
    warning('No IVF files found for DTLZ2 M2 (pattern: *DTLZ2_M2_D11_30*.mat).');
else
    [med_file, med_igd] = local_find_median_run(ivf_paths);
    fprintf('  Median run: %s (IGD=%.6g)\n', med_file, med_igd);

    objs = local_extract_objectives(med_file);
    fprintf('  Population size: %d, objectives: %d\n', size(objs, 1), size(objs, 2));

    T = array2table(objs, 'VariableNames', {'f1', 'f2'});
    writetable(T, fullfile(outdir, 'DTLZ2_M2_IVFSPEA2_median.csv'));

    prob = DTLZ2('M', 2, 'D', 11);
    true_pf = prob.GetOptimum(1000);
    T_pf = array2table(true_pf, 'VariableNames', {'f1', 'f2'});
    writetable(T_pf, fullfile(outdir, 'DTLZ2_M2_truePF.csv'));
    fprintf('  True PF points: %d\n', size(true_pf, 1));
end

%% =====================================================================
%% 2) WFG2, M=3 (synthetic failure case)
%% =====================================================================
fprintf('\n--- WFG2 M=3 ---\n');

ivf_paths = local_list_files(ivf_dir, '*WFG2_M3_D12_30*.mat');
fprintf('  IVF files found: %d\n', numel(ivf_paths));

if isempty(ivf_paths)
    warning('No IVF files found for WFG2 M3 (pattern: *WFG2_M3_D12_30*.mat).');
else
    [med_file, med_igd] = local_find_median_run(ivf_paths);
    fprintf('  Median run: %s (IGD=%.6g)\n', med_file, med_igd);

    objs = local_extract_objectives(med_file);
    fprintf('  Population size: %d, objectives: %d\n', size(objs, 1), size(objs, 2));

    T = array2table(objs, 'VariableNames', {'f1', 'f2', 'f3'});
    writetable(T, fullfile(outdir, 'WFG2_M3_IVFSPEA2_median.csv'));

    prob = WFG2('M', 3, 'D', 12);
    true_pf = prob.GetOptimum(1000);
    T_pf = array2table(true_pf, 'VariableNames', {'f1', 'f2', 'f3'});
    writetable(T_pf, fullfile(outdir, 'WFG2_M3_truePF.csv'));
    fprintf('  True PF points: %d\n', size(true_pf, 1));
end

%% =====================================================================
%% 3) RWMOP9, M=2 (engineering, multi-algorithm)
%% =====================================================================
fprintf('\n--- RWMOP9 M=2 (multi-algorithm) ---\n');

algorithms = {'IVFSPEA2', 'SPEA2', 'NSGAIII', 'ARMOEA'};
for a = 1:numel(algorithms)
    algo = algorithms{a};
    adir = fullfile(eng_root, sprintf('%s_RWMOP9_M2', algo));
    apaths = local_list_files(adir, '*.mat');
    fprintf('  %s: %d files\n', algo, numel(apaths));

    if isempty(apaths)
        fprintf('    SKIPPED (no files)\n');
        continue;
    end

    [med_file, med_igd] = local_find_median_run(apaths);
    fprintf('    Median run: %s (IGD=%.6g)\n', med_file, med_igd);

    objs = local_extract_objectives(med_file);
    fprintf('    Population size: %d, objectives: %d\n', size(objs, 1), size(objs, 2));

    T = array2table(objs, 'VariableNames', {'f1', 'f2'});
    out_name = sprintf('RWMOP9_M2_%s_median.csv', algo);
    writetable(T, fullfile(outdir, out_name));
end

fprintf('\n=== Done. CSVs saved to: %s ===\n', outdir);
fprintf('Next step: python src/python/analysis/generate_paper_figures.py\n');


%% ===== Local helpers =====
function folder = local_pick_ivf_dir(data_root)
    candidates = {'IVFSPEA2', 'IVFSPEA2V2'};
    best_count = -1;
    folder = '';
    for i = 1:numel(candidates)
        c = fullfile(data_root, candidates{i});
        if ~isfolder(c)
            continue;
        end
        n = numel(dir(fullfile(c, '*_30*.mat')));
        if n > best_count
            best_count = n;
            folder = c;
        end
    end
    if isempty(folder)
        error('Could not locate IVF data folder under %s', data_root);
    end
end

function paths = local_list_files(folder, pattern)
    if ~isfolder(folder)
        paths = {};
        return;
    end
    files = dir(fullfile(folder, pattern));
    if isempty(files)
        paths = {};
        return;
    end
    [~, idx] = sort({files.name});
    files = files(idx);
    paths = arrayfun(@(f) fullfile(f.folder, f.name), files, 'UniformOutput', false);
end

function [median_file, median_igd] = local_find_median_run(matfiles)
    n = numel(matfiles);
    igd_vals = nan(n, 1);
    for i = 1:n
        S = load(matfiles{i}, 'metric');
        if ~isfield(S, 'metric')
            error('File %s does not contain field "metric".', matfiles{i});
        end
        igd_vals(i) = local_final_igd(S.metric);
    end

    if all(isnan(igd_vals))
        error('Unable to extract IGD from provided files.');
    end

    med = median(igd_vals, 'omitnan');
    [~, idx] = min(abs(igd_vals - med));
    median_file = matfiles{idx};
    median_igd = igd_vals(idx);
end

function igd = local_final_igd(metric)
    igd = NaN;
    if isstruct(metric)
        if isfield(metric, 'IGD')
            vals = metric.IGD;
            igd = vals(end);
            return;
        end
    end
    if iscell(metric)
        vals = metric{end};
        if isnumeric(vals)
            igd = vals(end);
            return;
        end
    end
    error('Unsupported metric format for IGD extraction.');
end

function objs = local_extract_objectives(matfile)
    S = load(matfile, 'result');
    if ~isfield(S, 'result')
        error('File %s does not contain field "result".', matfile);
    end

    result = S.result;
    last_idx = size(result, 1);
    solutions = result{last_idx, 2};

    if isa(solutions, 'SOLUTION')
        objs = solutions.objs;
        return;
    end

    if isobject(solutions)
        try
            objs = cat(1, solutions.obj);
            return;
        catch
            objs = solutions.objs;
            return;
        end
    end

    error('Cannot extract objectives from %s', matfile);
end

%% probe_rwmop_feasibility.m
% Quick feasibility probe across RWMOP1..RWMOP50 for one algorithm.
%
% Environment controls:
%   PROBE_ALGO     = IVFSPEA2 | SPEA2 | SPEA2SDE | MFOSPEA2 | NSGAII | NSGAIII | MOEAD | AGEMOEAII | ARMOEA
%                    (default: IVFSPEA2)
%   PROBE_FROM     = first RWMOP id (default: 1)
%   PROBE_TO       = last RWMOP id (default: 50)
%   PROBE_RUNS     = runs per problem (default: 1)
%   PROBE_MAXFE    = max function evaluations (default: 50000)
%   PROBE_WORKERS  = parallel workers (optional)
%
% Usage:
%   matlab -batch "run('experiments/probe_rwmop_feasibility.m')"

project_root = '/home/pedro/desenvolvimento/ivfspea2';
platemo_dir  = fullfile(project_root, 'src', 'matlab', 'lib', 'PlatEMO');
platemo_data = fullfile(platemo_dir, 'Data');
addpath(genpath(platemo_dir));

algo_name = upper(strtrim(getenv('PROBE_ALGO')));
if isempty(algo_name)
    algo_name = 'IVFSPEA2';
end

id_from = str2double(getenv('PROBE_FROM'));
if isnan(id_from) || id_from < 1
    id_from = 1;
end

id_to = str2double(getenv('PROBE_TO'));
if isnan(id_to) || id_to < id_from
    id_to = 50;
end

num_runs = str2double(getenv('PROBE_RUNS'));
if isnan(num_runs) || num_runs < 1
    num_runs = 1;
end

maxFE = str2double(getenv('PROBE_MAXFE'));
if isnan(maxFE) || maxFE <= 0
    maxFE = 50000;
end

workers = str2double(getenv('PROBE_WORKERS'));
if isnan(workers) || workers <= 0
    workers = [];
end

C_val = 0.11;  R_val = 0.10;  M_val = 0;  V_val = 0;
Cycles_val = 3;  S_val = 1;  N_Offspring_val = 1;
EARN_val = 0;  N_Obj_Limit_val = 0;

switch algo_name
    case 'IVFSPEA2'
        algo_spec = {@IVFSPEA2, C_val, R_val, M_val, V_val, Cycles_val, S_val, N_Offspring_val, EARN_val, N_Obj_Limit_val};
    case 'SPEA2'
        algo_spec = @SPEA2;
    case 'SPEA2SDE'
        algo_spec = @SPEA2SDE;
    case 'MFOSPEA2'
        algo_spec = @MFOSPEA2;
    case 'NSGAII'
        algo_spec = @NSGAII;
    case 'NSGAIII'
        algo_spec = @NSGAIII;
    case 'MOEAD'
        algo_spec = @MOEAD;
    case 'AGEMOEAII'
        algo_spec = @AGEMOEAII;
    case 'ARMOEA'
        algo_spec = @ARMOEA;
    otherwise
        error('Unsupported PROBE_ALGO=%s', algo_name);
end

probe_data_dir = fullfile(project_root, 'data', 'engineering_probe', algo_name);
if ~isfolder(probe_data_dir)
    mkdir(probe_data_dir);
end

out_dir = fullfile(project_root, 'results', 'engineering_screening');
if ~isfolder(out_dir)
    mkdir(out_dir);
end

if isempty(gcp('nocreate'))
    if isempty(workers)
        parpool('local');
    else
        parpool('local', workers);
    end
end

fprintf('=== RWMOP feasibility probe ===\n');
fprintf('Algorithm: %s | IDs: %d..%d | Runs/problem: %d | maxFE: %d\n', algo_name, id_from, id_to, num_runs, maxFE);

rows = {};
run_ids = 1:num_runs;
N_pop = 100;
N_save = 10;

for pid = id_from:id_to
    problem_name = sprintf('RWMOP%d', pid);
    if exist(problem_name, 'file') ~= 2
        continue;
    end

    problem = feval(problem_name);
    M_obj = problem.M;
    D_var = problem.D;

    cfg_name = sprintf('%s_%s_M%d', algo_name, problem_name, M_obj);
    result_folder = fullfile(probe_data_dir, cfg_name);
    if ~isfolder(result_folder)
        mkdir(result_folder);
    end

    found_runs = local_list_runs(result_folder, algo_name, problem_name, M_obj);
    missing_runs = setdiff(run_ids, found_runs);

    if ~isempty(missing_runs)
        fprintf('[RUN] %s missing %d runs\n', cfg_name, numel(missing_runs));
        run_errors = cell(1, numel(missing_runs));
        problem_handle = str2func(problem_name);
        parfor ri = 1:numel(missing_runs)
            r = missing_runs(ri);
            try
                platemo('algorithm', algo_spec, ...
                        'problem', problem_handle, ...
                        'N', N_pop, ...
                        'M', M_obj, ...
                        'maxFE', maxFE, ...
                        'save', N_save, ...
                        'run', r, ...
                        'metName', {'IGD','HV'});
                run_errors{ri} = '';
            catch ME
                run_errors{ri} = sprintf('run %d: %s', r, ME.message);
            end
        end
        bad = find(~cellfun(@isempty, run_errors));
        if ~isempty(bad)
            fprintf('  [WARN] %d run failures for %s\n', numel(bad), cfg_name);
        end
    end

    default_folder = fullfile(platemo_data, algo_name);
    local_move_problem_files(default_folder, result_folder, algo_name, problem_name, M_obj);

    found_runs = local_list_runs(result_folder, algo_name, problem_name, M_obj);
    used_runs = intersect(found_runs, run_ids);

    feasible_runs = 0;
    feasible_points = [];
    for r = used_runs
        fpath = local_run_file(result_folder, algo_name, problem_name, M_obj, r);
        if isempty(fpath)
            continue;
        end
        n_feas = local_feasible_points(fpath);
        feasible_points(end+1) = n_feas; %#ok<AGROW>
        if n_feas > 0
            feasible_runs = feasible_runs + 1;
        end
    end

    if isempty(feasible_points)
        med_feasible_points = NaN;
    else
        med_feasible_points = median(feasible_points);
    end

    rows(end+1,:) = {problem_name, M_obj, D_var, numel(used_runs), feasible_runs, med_feasible_points, feasible_runs / max(1,numel(used_runs))}; %#ok<AGROW>

    fprintf('[%s] used=%d feasible_runs=%d median_feasible_points=%.1f\n', ...
        problem_name, numel(used_runs), feasible_runs, med_feasible_points);
end

out_file = fullfile(out_dir, sprintf('rwmop_feasibility_probe_%s.csv', lower(algo_name)));
fid = fopen(out_file, 'w');
fprintf(fid, 'Problem,M,D,UsedRuns,FeasibleRuns,MedianFeasiblePoints,FeasibleRunRate\n');
for i = 1:size(rows,1)
    fprintf(fid, '%s,%d,%d,%d,%d,%.6g,%.6g\n', rows{i,1}, rows{i,2}, rows{i,3}, rows{i,4}, rows{i,5}, rows{i,6}, rows{i,7});
end
fclose(fid);

fprintf('\nSaved: %s\n', out_file);
delete(gcp('nocreate'));

%% ===== Local helpers =====
function runs = local_list_runs(folder, algo_name, problem_name, M_obj)
runs = [];
if ~isfolder(folder)
    return;
end

files = dir(fullfile(folder, '*.mat'));
if isempty(files)
    return;
end

prefix = sprintf('%s_%s_M%d_', algo_name, problem_name, M_obj);
for i = 1:numel(files)
    fname = files(i).name;
    if ~startsWith(fname, prefix)
        continue;
    end
    tk = regexp(fname, '_(\d+)\.mat$', 'tokens', 'once');
    if isempty(tk)
        continue;
    end
    r = str2double(tk{1});
    if ~isnan(r)
        runs(end+1) = r; %#ok<AGROW>
    end
end
runs = unique(runs);
end

function local_move_problem_files(default_folder, result_folder, algo_name, problem_name, M_obj)
if ~isfolder(default_folder)
    return;
end

files = dir(fullfile(default_folder, '*.mat'));
if isempty(files)
    files = dir(fullfile(default_folder, '**', '*.mat'));
end

prefix = sprintf('%s_%s_M%d_', algo_name, problem_name, M_obj);
for i = 1:numel(files)
    if ~startsWith(files(i).name, prefix)
        continue;
    end
    src = fullfile(files(i).folder, files(i).name);
    dst = fullfile(result_folder, files(i).name);
    if isfile(dst)
        continue;
    end
    movefile(src, result_folder);
end
end

function fpath = local_run_file(folder, algo_name, problem_name, M_obj, run_id)
fpath = '';
prefix = sprintf('%s_%s_M%d_', algo_name, problem_name, M_obj);
files = dir(fullfile(folder, '*.mat'));
for i = 1:numel(files)
    fname = files(i).name;
    if ~startsWith(fname, prefix)
        continue;
    end
    tk = regexp(fname, '_(\d+)\.mat$', 'tokens', 'once');
    if isempty(tk)
        continue;
    end
    r = str2double(tk{1});
    if ~isnan(r) && r == run_id
        fpath = fullfile(files(i).folder, files(i).name);
        return;
    end
end
end

function n_feasible = local_feasible_points(file_path)
n_feasible = 0;
try
    d = load(file_path);
    if ~isfield(d, 'result') || ~iscell(d.result) || isempty(d.result)
        return;
    end
    pop = d.result{end};
    if iscell(pop) && ~isempty(pop)
        pop = pop{end};
    end
    if isempty(pop)
        return;
    end
    if ~isobject(pop)
        return;
    end
    cons = pop.cons;
    if isempty(cons)
        n_feasible = numel(pop);
    else
        n_feasible = sum(all(cons <= 0, 2));
    end
catch
    n_feasible = 0;
end
end

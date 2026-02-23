% run_tests.m - Execute all MATLAB unit tests for IVF-SPEA2
%
% Usage:
%   matlab -batch "run('tests/matlab/run_tests.m')"
%   or from MATLAB: run('tests/matlab/run_tests.m')

% Add source directories to path
project_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(project_root, 'src', 'matlab', 'ivf_spea2'));
addpath(genpath(fullfile(project_root, 'src', 'matlab', 'lib', 'PlatEMO')));

% Run all tests in the tests/matlab directory
test_dir = fileparts(mfilename('fullpath'));
results = runtests(test_dir, 'IncludeSubfolders', true);

% Display results
disp(results);

% Return exit code
if any([results.Failed])
    fprintf('\n❌ TESTS FAILED: %d of %d\n', sum([results.Failed]), numel(results));
    if ~isempty(getenv('CI'))
        exit(1);
    end
else
    fprintf('\n✅ ALL TESTS PASSED: %d of %d\n', sum([results.Passed]), numel(results));
end

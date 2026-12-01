% Evaluate_All
% Evaluates every result file in Results_v2 and writes:
%   Results_v2/Summary/AllRuns.csv   one row per run, reference and protocol
%   Results_v2/Summary/Summary.csv   mean and std per configuration
%   Results_v2/Summary/Selected_<file>.mat   selected complexes per run
% Send the two CSV files (and the Logs folder) back for the analysis.

clc;
clear;

root = LAMOC_Root();
resDir = fullfile(root, 'Results_v2');
outDir = fullfile(resDir, 'Summary');
if ~exist(outDir, 'dir'), mkdir(outDir); end

files = dir(fullfile(resDir, '**', 'LAMOC_*.mat'));
% Smoke-test and timing runs are not part of the paper
isTest = contains({files.name}, '_SMOKE_') | contains({files.name}, '_TIMING_');
files = files(~isTest);
fprintf('Result files found: %d\n', numel(files));

allT = {};

for k = 1:numel(files)
    f = fullfile(files(k).folder, files(k).name);
    fprintf('\n[%d/%d] %s\n', k, numel(files), files(k).name);
    try
        [T, Selected] = LAMOC_Evaluate(f);
        allT{end+1} = T; %#ok<SAGROW>
        [~, base] = fileparts(f);
        save(fullfile(outDir, ['Selected_' base '.mat']), 'Selected', '-v7.3');
    catch err
        fprintf('  FAILED: %s\n', err.message);
    end
end

if isempty(allT)
    error('No result file could be evaluated.');
end

T = vertcat(allT{:});
writetable(T, fullfile(outDir, 'AllRuns.csv'));

numVars = {'Obj1', 'Obj2', 'RunTimeSec', 'MemUsedMB', 'Total', 'Coverage', 'TP', ...
           'Precision', 'Recall', 'F1', 'MMR', 'MeanSize', 'MedianSize', 'FracSize3', 'MaxSize'};

S = groupsummary(T, {'Dataset', 'Variant', 'Tag', 'Reference', 'Protocol'}, {'mean', 'std'}, numVars);
writetable(S, fullfile(outDir, 'Summary.csv'));

fprintf('\nWritten:\n  %s\n  %s\n', fullfile(outDir, 'AllRuns.csv'), fullfile(outDir, 'Summary.csv'));

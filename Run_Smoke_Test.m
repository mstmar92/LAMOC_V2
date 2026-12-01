% Run_Smoke_Test
% Step 2 of the revision experiments (after Build_All_GO_Layers).
% Takes about 15 to 30 minutes. It checks that everything works before
% the long runs start, and estimates the total running time.
%
%   1) all input files exist
%   2) 4-Collins.mat and 5-Collins.mat are the same network
%   3) the new Wang builder reproduces the earlier implementation
%   4) every variant runs and can be evaluated (tiny runs on Yeast-D1)
%   5) time per generation of FULL and TOPO on every network
%
% Send the log file in Logs/ back after it finishes.

clc;
clear;

root = LAMOC_Root();
addpath(fullfile(root, 'tests'));

logDir = fullfile(root, 'Logs');
if ~exist(logDir, 'dir'), mkdir(logDir); end
diary(fullfile(logDir, sprintf('Smoke_%s.txt', datestr(now, 'yyyy-mm-dd_HH-MM-SS'))));
diary on;

fprintf('LAMOC %s | MATLAB %s | cores %d\n', LAMOC_Version(), version, feature('numcores'));

% ============================================================
% 1) Input files
% ============================================================
fprintf('\n===== 1) Input files =====\n');
names = LAMOC_Datasets();
missing = {};
for d = 1:numel(names)
    D = LAMOC_Datasets(names{d});
    req = {D.ProteinFile, D.GAF, D.OBO, LAMOC_GOLayerFile(names{d}, 'ALL')};
    for k = 1:numel(D.Refs)
        req{end+1} = D.Refs(k).File; %#ok<SAGROW>
        if ~isempty(D.Refs(k).KnownFile)
            req{end+1} = D.Refs(k).KnownFile; %#ok<SAGROW>
        end
    end
    for q = 1:numel(req)
        if ~exist(req{q}, 'file')
            missing{end+1} = req{q}; %#ok<SAGROW>
        end
    end
end
missing = unique(missing);
if isempty(missing)
    fprintf('All input files found.\n');
else
    fprintf('MISSING files:\n');
    fprintf('  %s\n', missing{:});
end

% ============================================================
% 2) Collins-PM: 4-Collins.mat vs 5-Collins.mat
% ============================================================
fprintf('\n===== 2) 4-Collins vs 5-Collins =====\n');
P = fullfile(root, 'DataSets', 'Protein');
A4 = load(fullfile(P, '4-Collins.mat'), 'A', 'ProteinLabel', 'KnownProteins');
A5 = load(fullfile(P, '5-Collins.mat'), 'A', 'ProteinLabel', 'KnownProteins');
fprintf('Same labels  : %d\n', isequal(LAMOC_NormalizeLabels(A4.ProteinLabel), LAMOC_NormalizeLabels(A5.ProteinLabel)));
fprintf('Same network : %d\n', isequal(sparse(double(A4.A)), sparse(double(A5.A))));
fprintf('Known proteins (CYC2008 / MIPS): %d / %d\n', sum(A4.KnownProteins ~= -1), sum(A5.KnownProteins ~= -1));

% ============================================================
% 3) GO builder equivalence
% ============================================================
fprintf('\n===== 3) GO builder equivalence =====\n');
Test_GO_Equivalence('Collins', 200);
Test_GO_Equivalence('Yeast-D1', 200);

% ============================================================
% 4) Every variant, tiny runs on Yeast-D1
% ============================================================
fprintf('\n===== 4) Variants on Yeast-D1 (2 runs, 20 individuals, 5 generations) =====\n');
if isempty(gcp('nocreate'))
    parpool('local', min(44, feature('numcores')));
end

tiny = LAMOC_DefaultParams();
tiny.PopSize = 20;
tiny.Generations = 5;

variants = {'TOPO', 'PPI_GO', 'MUT', 'REP', 'FULL'};
for v = 1:numel(variants)
    f = LAMOC_RunExperiment('Yeast-D1', variants{v}, 2, ...
        struct('Params', tiny, 'Tag', 'SMOKE', 'Overwrite', true));
    T = LAMOC_Evaluate(f);
    disp(T(:, {'Variant', 'Run', 'Reference', 'Protocol', 'Total', 'Precision', 'Recall', 'F1', 'MMR'}));
end

% ============================================================
% 5) Time per generation (1 run, 100 individuals, 3 generations)
% ============================================================
fprintf('\n===== 5) Timing =====\n');
timing = LAMOC_DefaultParams();
timing.Generations = 3;

TimingRows = {};
for d = 1:numel(names)
    for v = {'TOPO', 'FULL'}
        f = LAMOC_RunExperiment(names{d}, v{1}, 1, ...
            struct('Params', timing, 'Tag', 'TIMING', 'Overwrite', true));
        R = load(f);
        g = R.ResultsGroup(1).Results.Meta.GenerationTime;
        perGen = mean(g(2:end));
        TimingRows(end+1, :) = {names{d}, v{1}, perGen, perGen * 100 / 60}; %#ok<SAGROW>
    end
end

Timing = cell2table(TimingRows, 'VariableNames', {'Dataset', 'Variant', 'SecPerGeneration', 'MinutesPerRun100Gen'});
disp(Timing);
writetable(Timing, fullfile(logDir, 'Timing.csv'));

fprintf('\nSmoke test finished. Send the log file and Logs/Timing.csv.\n');
diary off;

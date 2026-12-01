% Run_All_Experiments
% Step 3 of the revision experiments (after Run_Smoke_Test).
% Runs every experiment of the revised paper with all workers busy.
% The script can be stopped and started again at any time: finished runs
% are kept and only missing runs are executed.
%
% Batches (one per dataset, so each worker holds only one network):
%   1) Yeast-D1, Yeast-D2, Collins-PM: FULL, 10 runs (Tables 4 and 5)
%   2) Collins, Gavin, Krogan, DIP-Hsapi:
%        FULL, TOPO, PPI_GO, MUT, REP, FULL_NOCC, 30 runs each
%        + sensitivity on Collins and DIP-Hsapi (FULL, 10 runs per setting,
%          one parameter at a time; runs 1 to 10 of FULL are the default)
% At the end, Evaluate_All is called.

clc;
clear;

root = LAMOC_Root();
logDir = fullfile(root, 'Logs');
if ~exist(logDir, 'dir'), mkdir(logDir); end
diary(fullfile(logDir, sprintf('RunAll_%s.txt', datestr(now, 'yyyy-mm-dd_HH-MM-SS'))));
diary on;

if isempty(gcp('nocreate'))
    parpool('local', min(44, feature('numcores')));
end

P0 = LAMOC_DefaultParams();

Sens = {
    'Pm',                      [0.1 0.3]
    'Mut.GOAddThreshold',      [0.10 0.20]
    'Mut.GOPruneThreshold',    [0.05 0.20]
    'Repair.CoreThreshold',    [0.50 0.70]
    'Repair.RemoveThreshold',  [0.15 0.35]
};

Batches = {};

% 1) protocol-matched datasets
B = [];
for d = {'Yeast-D1', 'Yeast-D2', 'Collins-PM'}
    B = AddJob(B, d{1}, 'FULL', 10, '', P0);
end
Batches{end+1} = B;

% 2) primary datasets
for d = {'Collins', 'Gavin', 'Krogan', 'DIP-Hsapi'}
    B = [];
    for v = {'FULL', 'TOPO', 'PPI_GO', 'MUT', 'REP', 'FULL_NOCC'}
        B = AddJob(B, d{1}, v{1}, 30, '', P0);
    end
    if any(strcmp(d{1}, {'Collins', 'DIP-Hsapi'}))
        for s = 1:size(Sens, 1)
            for val = Sens{s, 2}
                Ps = LAMOC_SetParam(P0, Sens{s, 1}, val);
                tag = sprintf('SENS_%s_%s', strrep(Sens{s, 1}, '.', '-'), strrep(sprintf('%.2f', val), '.', 'p'));
                B = AddJob(B, d{1}, 'FULL', 10, tag, Ps);
            end
        end
    end
    Batches{end+1} = B; %#ok<SAGROW>
end

tAll = tic;
for b = 1:numel(Batches)
    fprintf('\n################ Batch %d / %d ################\n', b, numel(Batches));
    try
        LAMOC_RunBatch(Batches{b});
    catch err
        fprintf('BATCH FAILED: %s\n', err.message);
    end
    fprintf('Total elapsed: %.2f h\n', toc(tAll) / 3600);
end

diary off;

Evaluate_All;


function B = AddJob(B, dataset, variant, runs, tag, params)
    J = struct('Dataset', dataset, 'Variant', variant, 'Runs', runs, ...
               'Tag', tag, 'Params', params, 'Overwrite', false);
    if isempty(B)
        B = J;
    else
        B(end+1) = J;
    end
end

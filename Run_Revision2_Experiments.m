% Run_Revision2_Experiments
% Experiments for the revised framework (GO objective + core-boundary
% repair, without mutation). The REP results of Run_All_Experiments are
% reused as they are; this script adds only what is missing.
% Like Run_All_Experiments, it can be stopped and started again.
%
% Batches (in order of importance):
%   1) Yeast-D1, Yeast-D2, Collins-PM: REP, 10 runs (Tables 4 and 5)
%   2) Collins, Gavin, Krogan, DIP-Hsapi:
%        TOPO_REP, REP_NOCC, REP_NOGO, 30 runs each
%        + sensitivity of the repair on Collins and DIP-Hsapi
%          (REP, 10 runs per setting, one parameter at a time;
%           runs 1 to 10 of REP are the default setting)
% At the end, Evaluate_All is called.

clc;
clear;

root = LAMOC_Root();
logDir = fullfile(root, 'Logs');
if ~exist(logDir, 'dir'), mkdir(logDir); end
diary(fullfile(logDir, sprintf('Revision2_%s.txt', datestr(now, 'yyyy-mm-dd_HH-MM-SS'))));
diary on;

if isempty(gcp('nocreate'))
    parpool('local', min(44, feature('numcores')));
end

P0 = LAMOC_DefaultParams();

Sens = {
    'Repair.CoreThreshold',    [0.50 0.70]
    'Repair.RemoveThreshold',  [0.15 0.35]
    'Repair.AddThreshold',     [0.35 0.55]
    'Repair.GammaGO',          [0.10 0.30]
};

Batches = {};

% 1) protocol-matched datasets
B = [];
for d = {'Yeast-D1', 'Yeast-D2', 'Collins-PM'}
    B = AddJob(B, d{1}, 'REP', 10, '', P0);
end
Batches{end+1} = B;

% 2) primary datasets
for d = {'Collins', 'Gavin', 'Krogan', 'DIP-Hsapi'}
    B = [];
    for v = {'TOPO_REP', 'REP_NOCC', 'REP_NOGO'}
        B = AddJob(B, d{1}, v{1}, 30, '', P0);
    end
    if any(strcmp(d{1}, {'Collins', 'DIP-Hsapi'}))
        for s = 1:size(Sens, 1)
            for val = Sens{s, 2}
                Ps = LAMOC_SetParam(P0, Sens{s, 1}, val);
                tag = sprintf('SENS_%s_%s', strrep(Sens{s, 1}, '.', '-'), strrep(sprintf('%.2f', val), '.', 'p'));
                B = AddJob(B, d{1}, 'REP', 10, tag, Ps);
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

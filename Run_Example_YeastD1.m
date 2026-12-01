% Run_Example_YeastD1
% Example that runs LAMOC on the Yeast-D1 network with the data files
% included in this repository:
%   DataSets/Protein/1-Protein-Yeast-D1-Files.mat   PPI network
%   DataSets/Complex/Complex-D1-Files.mat           reference complexes
%   DataSets/GO_v2/GO_Wang_Yeast-D1_ALL.mat         GO layer (Wang, BMA)
%
% The GO layer is provided ready to use, so the GAF and OBO files are
% not needed for this example.
%
% One run takes about 40 to 70 minutes on one core (2.2 GHz Xeon).
% In the paper, 10 runs were used for Yeast-D1.

clc;
clear;

NumRuns = 1;            % number of independent runs (paper: 10)

root = LAMOC_Root();
needed = {fullfile(root, 'DataSets', 'Protein', '1-Protein-Yeast-D1-Files.mat'), ...
          fullfile(root, 'DataSets', 'Complex', 'Complex-D1-Files.mat'), ...
          LAMOC_GOLayerFile('Yeast-D1', 'ALL')};
for k = 1:numel(needed)
    if ~exist(needed{k}, 'file')
        error('Missing file: %s', needed{k});
    end
end

% LAMOC (code name REP): GO objective + core-boundary repair
ResultFile = LAMOC_RunExperiment('Yeast-D1', 'REP', NumRuns);

% Evaluation with both protocols of the paper
T = LAMOC_Evaluate(ResultFile);

fprintf('\nLAMOC on Yeast-D1, %d run(s)\n', NumRuns);
fprintf('%-18s %10s %10s %10s\n', 'Protocol', 'Precision', 'Recall', 'F-score');
protocols = {'fair', 'legacy_idealsel', 'legacy_bestF1'};
for p = 1:numel(protocols)
    rows = strcmp(string(T.Protocol), protocols{p});
    if any(rows)
        fprintf('%-18s %10.4f %10.4f %10.4f\n', protocols{p}, ...
            mean(T.Precision(rows)), mean(T.Recall(rows)), mean(T.F1(rows)));
    end
end
fprintf('\nPaper (mean of 10 runs): fair 0.7976, legacy_idealsel 0.8836, legacy_bestF1 0.8950\n');

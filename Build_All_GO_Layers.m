% Build_All_GO_Layers
% Step 1 of the revision experiments.
% Builds every Wang GO layer used by LAMOC from one GAF/OBO version:
%   ALL  (BP + MF + CC) for all seven networks
%   BPMF (BP + MF only) for the four primary networks (FULL_NOCC variant)
% NOT-qualified annotations are removed in both.
%
% Output: DataSets/GO_v2/GO_Wang_<Dataset>_<ALL|BPMF>.mat
% Existing files are skipped; set Overwrite = true to rebuild.

clc;
clear;

Overwrite = false;

root = LAMOC_Root();
logDir = fullfile(root, 'Logs');
if ~exist(logDir, 'dir'), mkdir(logDir); end
diary(fullfile(logDir, sprintf('Build_GO_%s.txt', datestr(now, 'yyyy-mm-dd_HH-MM-SS'))));
diary on;

allDatasets = LAMOC_Datasets();
primary = {'Gavin', 'Collins', 'Krogan', 'DIP-Hsapi'};

D0 = LAMOC_Datasets(allDatasets{1});
GO = GO_ReadOBO(D0.OBO);

jobs = {};
for d = 1:numel(allDatasets)
    jobs(end+1, :) = {allDatasets{d}, 'ALL', {'P', 'F', 'C'}}; %#ok<SAGROW>
end
for d = 1:numel(primary)
    jobs(end+1, :) = {primary{d}, 'BPMF', {'P', 'F'}}; %#ok<SAGROW>
end

Summary = cell(size(jobs, 1), 1);

for k = 1:size(jobs, 1)

    name = jobs{k, 1};
    tag = jobs{k, 2};
    D = LAMOC_Datasets(name);
    outFile = LAMOC_GOLayerFile(name, tag);

    if exist(outFile, 'file') && ~Overwrite
        fprintf('Exists, skipping: %s\n', outFile);
    else
        opts = struct('GO', GO, 'Aspects', {jobs{k, 3}}, 'ExcludeNOT', true);
        GO_BuildWangLayer(D.ProteinFile, D.GAF, outFile, opts);
    end

    S = load(outFile, 'Meta');
    st = S.Meta.Stats;
    Summary{k} = sprintf('%-11s %-4s  annotated %4d/%4d  BP %5d  MF %4d  CC %4d  NOT removed %6d', ...
        name, tag, st.AnnotatedProteinsAfterOBO, st.N, ...
        st.DistinctTermsBP, st.DistinctTermsMF, st.DistinctTermsCC, st.RowsNOTRemoved);
end

fprintf('\n================ GO layer summary ================\n');
fprintf('%s\n', Summary{:});

diary off;

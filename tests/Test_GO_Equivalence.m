function Test_GO_Equivalence(datasetName, numPairs)
% Test_GO_Equivalence
% Checks that the new matrix-form Wang builder gives the same protein
% similarities as the earlier implementation (tests/legacy), using the
% same term sets. Also reports how much the new layer differs from the
% previous layer used in the paper (effect of removing NOT annotations
% and of the corrected GAF column parsing).
%
% Usage: Test_GO_Equivalence('Collins', 300)

    if nargin < 1, datasetName = 'Collins'; end
    if nargin < 2, numPairs = 300; end

    root = LAMOC_Root();
    addpath(fullfile(root, 'tests', 'legacy'));

    D = LAMOC_Datasets(datasetName);
    newFile = LAMOC_GOLayerFile(datasetName, 'ALL');
    S = load(newFile, 'A_go', 'termSets');

    annotated = find(~cellfun(@isempty, S.termSets));
    rng(7, 'twister');
    I = annotated(randi(numel(annotated), numPairs, 1));
    J = annotated(randi(numel(annotated), numPairs, 1));
    keep = I ~= J;
    I = I(keep); J = J(keep);

    GOold = Read_GO_OBO_Wang(D.OBO);
    memo = containers.Map('KeyType', 'char', 'ValueType', 'any');
    cache = containers.Map('KeyType', 'char', 'ValueType', 'double');

    newVals = full(S.A_go(sub2ind(size(S.A_go), I, J)));
    oldVals = zeros(size(newVals));
    for k = 1:numel(I)
        oldVals(k) = Wang_Protein_Similarity_BMA_Cached( ...
            S.termSets{I(k)}, S.termSets{J(k)}, GOold, 0.8, 0.6, memo, cache);
    end

    d = abs(newVals - oldVals);
    fprintf('\n[%s] New builder vs legacy implementation on %d pairs\n', datasetName, numel(I));
    fprintf('  max |difference| = %.3g   mean |difference| = %.3g\n', max(d), mean(d));

    if max(d) < 1e-9
        fprintf('  PASS: identical similarities.\n');
    else
        fprintf('  CHECK: differences found, send this output.\n');
    end

    % Comparison with the layer used in the submitted manuscript
    oldLayer = fullfile(root, 'DataSets', 'GO', sprintf('GO_Layer_%s_FMvPCI.mat', datasetName));
    if exist(oldLayer, 'file')
        L = load(oldLayer, 'A_go');
        a = S.A_go(:); b = L.A_go(:);
        nz = (a ~= 0) | (b ~= 0);
        r = corr(full(a(nz)), full(b(nz)));
        fprintf('  vs submitted layer: correlation = %.4f, mean |difference| = %.4f over %d pairs\n', ...
            r, full(mean(abs(a(nz) - b(nz)))), nnz(nz));
    end
end

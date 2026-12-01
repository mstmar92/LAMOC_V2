function GO_BuildWangLayer(ProteinFile, gafFile, outFile, opts)
% GO_BuildWangLayer
% Builds the GO semantic layer A_go of one PPI network:
%   * term-term similarity: Wang method, is_a = 0.8, part_of = 0.6,
%     maximum contribution over paths, zero across GO namespaces;
%   * protein-protein similarity: symmetric Best-Match Average (BMA);
%   * proteins without annotation get similarity 0; diagonal is 0.
%
% The mathematics is identical to the earlier
% Build_GO_Layer_Wang_From_GAF_Fast.m. The term-term similarities are
% computed in matrix form, which gives the same values much faster
% (checked by tests/Test_GO_Equivalence.m).
%
% opts.GO               preloaded GO from GO_ReadOBO (else opts.OBO is read)
% opts.OBO              path of go-basic.obo
% opts.Aspects          {'P','F','C'} (default) or {'P','F'} for no CC
% opts.ExcludeNOT       true (default)
% opts.ExcludeEvidence  {} (default)

    if nargin < 4, opts = struct(); end
    if ~isfield(opts, 'Aspects'),         opts.Aspects = {'P', 'F', 'C'}; end
    if ~isfield(opts, 'ExcludeNOT'),      opts.ExcludeNOT = true; end
    if ~isfield(opts, 'ExcludeEvidence'), opts.ExcludeEvidence = {}; end

    wIsA = 0.8;
    wPartOf = 0.6;

    tStart = tic;

    if isfield(opts, 'GO') && ~isempty(opts.GO)
        GO = opts.GO;
    else
        GO = GO_ReadOBO(opts.OBO);
    end

    fprintf('\nBuilding Wang GO layer\n  PPI : %s\n  GAF : %s\n  Aspects: %s | NOT removed: %d\n', ...
        ProteinFile, gafFile, strjoin(opts.Aspects, ''), opts.ExcludeNOT);

    % ---------------- Annotations ----------------
    exOpts = struct('Aspects', {opts.Aspects}, 'ExcludeNOT', opts.ExcludeNOT, ...
                    'ExcludeEvidence', {opts.ExcludeEvidence});

    [ProteinNames, rawSets, annStats] = GO_ExtractAnnotations(ProteinFile, gafFile, exOpts);
    N = numel(ProteinNames);

    % ---------------- Map identifiers to OBO terms ----------------
    protTerms = cell(N, 1);
    termSets = cell(N, 1);
    numUnknown = 0;

    for i = 1:N
        ids = rawSets{i};
        idx = zeros(numel(ids), 1);
        n = 0;
        for q = 1:numel(ids)
            key = char(ids(q));
            if isKey(GO.Index, key)
                n = n + 1;
                idx(n) = GO.Index(key);
            else
                numUnknown = numUnknown + 1;   % obsolete or unknown term
            end
        end
        idx = unique(idx(1:n));
        protTerms{i} = idx;
        termSets{i} = GO.ID(idx);
    end

    usedTerms = unique(vertcat(protTerms{:}));
    nU = numel(usedTerms);

    % position of each used term in usedTerms
    pos = zeros(numel(GO.ID), 1);
    pos(usedTerms) = 1:nU;
    for i = 1:N
        protTerms{i} = pos(protTerms{i});
    end

    annotated = find(~cellfun(@isempty, protTerms));
    M = numel(annotated);

    fprintf('Annotated proteins after OBO mapping: %d / %d | distinct terms: %d | unknown/obsolete ids: %d\n', ...
        M, N, nU, numUnknown);

    % ---------------- Term-term Wang similarity (matrix form) ----------------
    %   sim(a,b) = sum_{t in Anc(a) and Anc(b)} (S_a(t) + S_b(t)) / (SV(a) + SV(b))
    % With S the S-value matrix and B its 0/1 pattern, the numerator is
    % X + X' with X = S * B'.
    S = GO_WangSMatrix(GO, usedTerms, wIsA, wPartOf);
    SV = full(sum(S, 2));
    X = full(S * spones(S)');
    TS = X + X';
    clear X;
    TS = TS ./ (SV + SV');

    nsU = double(GO.NS(usedTerms));
    TS(nsU ~= nsU') = 0;          % different namespaces: zero similarity
    TS(1:nU+1:end) = 1;

    % ---------------- Protein-protein BMA ----------------
    nPairs = M * (M - 1) / 2;
    rows = zeros(nPairs, 1);
    cols = zeros(nPairs, 1);
    vals = zeros(nPairs, 1);
    cnt = 0;

    tPairs = tic;
    for a = 1:M
        i = annotated(a);
        Ti = protTerms{i};
        R = TS(Ti, :);
        for b = a+1:M
            j = annotated(b);
            sub = R(:, protTerms{j});
            sim = 0.5 * (mean(max(sub, [], 2)) + mean(max(sub, [], 1)));
            if sim > 0
                cnt = cnt + 1;
                rows(cnt) = i;
                cols(cnt) = j;
                vals(cnt) = sim;
            end
        end
        if mod(a, 250) == 0 || a == M
            fprintf('  proteins %d / %d | %.1f sec\n', a, M, toc(tPairs));
        end
    end

    rows = rows(1:cnt); cols = cols(1:cnt); vals = vals(1:cnt);
    A_go = sparse([rows; cols], [cols; rows], [vals; vals], N, N);
    A_go(1:N+1:end) = 0;

    % ---------------- Statistics (also used for Table 1) ----------------
    nsAll = double(GO.NS(usedTerms));
    stats = annStats;
    stats.AnnotatedProteinsAfterOBO = M;
    stats.DistinctTerms = nU;
    stats.DistinctTermsBP = sum(nsAll == 1);
    stats.DistinctTermsMF = sum(nsAll == 2);
    stats.DistinctTermsCC = sum(nsAll == 3);
    stats.UnknownOrObsoleteIds = numUnknown;
    stats.NonZeroPairs = cnt;
    stats.BuildSeconds = toc(tStart);

    Meta.Method = 'Wang (is_a 0.8, part_of 0.6) + BMA';
    Meta.Aspects = opts.Aspects;
    Meta.ExcludeNOT = opts.ExcludeNOT;
    Meta.ExcludeEvidence = opts.ExcludeEvidence;
    Meta.ProteinFile = ProteinFile;
    Meta.GAF = gafFile;
    Meta.OBO = GO.File;
    Meta.OBODataVersion = GO.DataVersion;
    Meta.LAMOCVersion = LAMOC_Version();
    Meta.Timestamp = datestr(now, 'yyyy-mm-dd HH:MM:SS');
    Meta.Stats = stats;

    outDir = fileparts(outFile);
    if ~isempty(outDir) && ~exist(outDir, 'dir')
        mkdir(outDir);
    end

    save(outFile, 'A_go', 'ProteinNames', 'termSets', 'wIsA', 'wPartOf', 'Meta', '-v7.3');

    fprintf('Saved %s | terms BP %d, MF %d, CC %d | %.1f sec\n', outFile, ...
        stats.DistinctTermsBP, stats.DistinctTermsMF, stats.DistinctTermsCC, stats.BuildSeconds);
end

% Analyze_Revision_Extras
% Additional analyses for the revised manuscript. No new LAMOC runs are
% needed; the script uses the selected solutions written by Evaluate_All.
%
%   1) Size distribution of predicted and reference complexes, and recall
%      of the reference complexes by size class           (Reviewer 2)
%   2) CC check: complexes found WITHOUT cellular-component terms
%      (LAMOC-noCC) are scored with a CC-only Wang layer and compared
%      with TOPO, size-matched random connected sets and the reference
%      complexes                                            (Reviewer 2, W4)
%   3) Case-study candidates on Collins and Krogan: partially matched and
%      unmatched predicted complexes with GO enrichment     (Reviewer 2)
%
% Input : Results_v2/Summary/Selected_LAMOC_<Dataset>_<Variant>_Runs*.mat
%         DataSets/GO_v2/GO_Wang_<Dataset>_ALL.mat
% Builds: DataSets/GO_v2/GO_Wang_<Dataset>_CC.mat (CC-only layer, once)
% Output: Results_v2/Extras/SizeDistribution.csv
%         Results_v2/Extras/RecallBySize.csv
%         Results_v2/Extras/CCRuns.csv, CCSummary.csv
%         Results_v2/Extras/CaseStudy_<Dataset>.txt
% Send the whole Results_v2/Extras folder back.

clc;
clear;

root = LAMOC_Root();
selDir = fullfile(root, 'Results_v2', 'Summary');
outDir = fullfile(root, 'Results_v2', 'Extras');
if ~exist(outDir, 'dir'), mkdir(outDir); end
logDir = fullfile(root, 'Logs');
if ~exist(logDir, 'dir'), mkdir(logDir); end
diary(fullfile(logDir, sprintf('Extras_%s.txt', datestr(now, 'yyyy-mm-dd_HH-MM-SS'))));
diary on;

primary = {'Gavin', 'Collins', 'Krogan', 'DIP-Hsapi'};
caseNets = {'Collins', 'Krogan'};
OS_THR = 0.20;
MIN_SIZE = 3;
rng(2026);

binEdges = [3 4; 4 6; 6 11; 11 21; 21 51; 51 Inf];   % [lo, hi)
binNames = {'3', '4-5', '6-10', '11-20', '21-50', '>50'};
nB = size(binEdges, 1);

D0 = LAMOC_Datasets(primary{1});
GO = GO_ReadOBO(D0.OBO);
termName = ReadTermNames(D0.OBO);
anc = AncestorSets(GO);
nT = numel(GO.ID);

sizeRows = {};
recRows = {};
ccRows = {};

for d = 1:numel(primary)

    name = primary{d};
    fprintf('\n================ %s ================\n', name);
    tNet = tic;

    D = LAMOC_Datasets(name);
    P = load(D.ProteinFile, 'A', 'ProteinLabel');
    A = spones(sparse(double(P.A)));
    A = spones(A + A');
    A(1:size(A,1)+1:end) = 0;
    labels = LAMOC_NormalizeLabels(P.ProteinLabel);
    N = numel(labels);
    deg = full(sum(A, 2));
    nbr = cell(N, 1);
    for i = 1:N
        nbr{i} = find(A(:, i))';
    end

    Ref = LAMOC_LoadReference(D, 1, labels, MIN_SIZE);
    refC = Ref.Complexes(:);
    rs = cellfun(@numel, refC);
    rbin = BinIndex(rs, binEdges);

    runs.LAMOC = LoadSelected(selDir, name, 'REP', labels);
    runs.TOPO  = LoadSelected(selDir, name, 'TOPO', labels);
    runs.NOCC  = LoadSelected(selDir, name, 'REP_NOCC', labels);

    % ======================= 1) Sizes =======================
    sizeRows(end+1, :) = [{name, 'Reference', numel(refC)}, SizeStats(rs, binEdges), {NaN}]; %#ok<SAGROW>

    for vn = {'TOPO', 'LAMOC'}
        R = runs.(vn{1});
        allS = [];
        nPer = zeros(numel(R), 1);
        fracBig = zeros(numel(R), 1);
        rec = nan(numel(R), nB);
        for r = 1:numel(R)
            c = R{r}(:);
            s = cellfun(@numel, c);
            allS = [allS; s]; %#ok<AGROW>
            nPer(r) = numel(c);
            covered = unique([c{:}]);
            big = c(s > 50);
            if ~isempty(big) && ~isempty(covered)
                fracBig(r) = numel(unique([big{:}])) / numel(covered);
            end
            [~, ~, refMatched] = MatchOS(c, refC, N);
            for b = 1:nB
                if any(rbin == b)
                    rec(r, b) = mean(refMatched(rbin == b));
                end
            end
        end
        sizeRows(end+1, :) = [{name, vn{1}, mean(nPer)}, SizeStats(allS, binEdges), {mean(fracBig)}]; %#ok<SAGROW>
        for b = 1:nB
            recRows(end+1, :) = {name, vn{1}, binNames{b}, sum(rbin == b), ...
                mean(rec(:, b), 'omitnan'), std(rec(:, b), 'omitnan')}; %#ok<SAGROW>
        end
    end

    % ======================= 2) CC check =======================
    ccFile = LAMOC_GOLayerFile(name, 'CC');
    if ~exist(ccFile, 'file')
        fprintf('Building CC-only GO layer for %s ...\n', name);
        GO_BuildWangLayer(D.ProteinFile, D.GAF, ccFile, ...
            struct('GO', GO, 'Aspects', {{'C'}}, 'ExcludeNOT', true));
    end
    C = load(ccFile, 'A_go', 'termSets');
    Acc = C.A_go;
    annCC = ~cellfun(@isempty, C.termSets);
    fprintf('CC-annotated proteins: %d of %d\n', sum(annCC), N);

    % reference (one set)
    v = cellfun(@(x) Coherence(x, Acc, annCC), refC);
    ccRows(end+1, :) = {name, 'Reference', 1, mean(v, 'omitnan'), median(v, 'omitnan'), ...
        mean(v >= 0.5, 'omitnan'), sum(~isnan(v))}; %#ok<SAGROW>

    for vn = {'NOCC', 'LAMOC', 'TOPO'}
        R = runs.(vn{1});
        for r = 1:numel(R)
            v = cellfun(@(x) Coherence(x, Acc, annCC), R{r}(:));
            ccRows(end+1, :) = {name, SetName(vn{1}), r, mean(v, 'omitnan'), median(v, 'omitnan'), ...
                mean(v(~isnan(v)) >= 0.5), sum(~isnan(v))}; %#ok<SAGROW>
        end
    end

    % size-matched random connected sets, one per LAMOC-noCC complex
    R = runs.NOCC;
    for r = 1:numel(R)
        c = R{r}(:);
        v = nan(numel(c), 1);
        for q = 1:numel(c)
            rc = RandomConnected(numel(c{q}), nbr, deg, N);
            v(q) = Coherence(rc, Acc, annCC);
        end
        ccRows(end+1, :) = {name, 'Random connected', r, mean(v, 'omitnan'), median(v, 'omitnan'), ...
            mean(v(~isnan(v)) >= 0.5), sum(~isnan(v))}; %#ok<SAGROW>
    end

    % ======================= 3) Case study =======================
    if any(strcmp(caseNets, name))
        G = load(LAMOC_GOLayerFile(name, 'ALL'), 'A_go', 'termSets');
        WriteCaseStudy(fullfile(outDir, sprintf('CaseStudy_%s.txt', name)), name, ...
            runs.LAMOC, refC, labels, A, G.A_go, G.termSets, GO, anc, termName, nT, N, OS_THR);
    end

    fprintf('%s done in %.1f min\n', name, toc(tNet) / 60);
end

% ======================= Write tables =======================
sizeNames = [{'Dataset', 'Set', 'ComplexesPerRun', 'Median', 'Q1', 'Q3', 'Max'}, ...
    strcat('Frac_', matlab.lang.makeValidName(binNames)), {'FracProteinsInComplexesOver50'}];
writetable(cell2table(sizeRows, 'VariableNames', sizeNames), fullfile(outDir, 'SizeDistribution.csv'));

writetable(cell2table(recRows, 'VariableNames', ...
    {'Dataset', 'Variant', 'RefSizeBin', 'NumRef', 'MeanRecall', 'StdRecall'}), ...
    fullfile(outDir, 'RecallBySize.csv'));

Tcc = cell2table(ccRows, 'VariableNames', ...
    {'Dataset', 'Set', 'Run', 'MeanCC', 'MedianCC', 'FracCCAtLeast05', 'NumScored'});
writetable(Tcc, fullfile(outDir, 'CCRuns.csv'));
Scc = groupsummary(Tcc, {'Dataset', 'Set'}, {'mean', 'std'}, {'MeanCC', 'MedianCC', 'FracCCAtLeast05'});
writetable(Scc, fullfile(outDir, 'CCSummary.csv'));

fprintf('\nAll outputs written to %s\n', outDir);
diary off;


% =====================================================================
% Local functions
% =====================================================================
function runs = LoadSelected(selDir, name, variant, labels)
    f = dir(fullfile(selDir, sprintf('Selected_LAMOC_%s_%s_Runs*.mat', name, variant)));
    if isempty(f)
        error('Selected file not found for %s %s', name, variant);
    end
    if numel(f) > 1
        error('More than one Selected file for %s %s', name, variant);
    end
    S = load(fullfile(f(1).folder, f(1).name), 'Selected');
    if ~isequal(S.Selected.ProteinLabel(:), labels(:))
        error('Protein order of %s differs from the network file.', f(1).name);
    end
    runs = S.Selected.Complexes;
    fprintf('Loaded %-10s %-9s %d runs\n', name, variant, numel(runs));
end


function n = SetName(v)
    switch v
        case 'NOCC',  n = 'LAMOC-noCC';
        case 'LAMOC', n = 'LAMOC';
        case 'TOPO',  n = 'TOPO';
        otherwise,    n = v;
    end
end


function b = BinIndex(s, edges)
    b = zeros(size(s));
    for k = 1:size(edges, 1)
        b(s >= edges(k, 1) & s < edges(k, 2)) = k;
    end
end


function c = SizeStats(s, edges)
    s = sort(double(s(:)));
    n = numel(s);
    if n == 0
        c = num2cell(nan(1, 4 + size(edges, 1)));
        return;
    end
    q = @(p) s(max(1, ceil(p * n)));
    fr = zeros(1, size(edges, 1));
    for k = 1:size(edges, 1)
        fr(k) = mean(s >= edges(k, 1) & s < edges(k, 2));
    end
    c = [{median(s), q(0.25), q(0.75), max(s)}, num2cell(fr)];
end


function [M, sizes] = ToSparseLocal(cx, N)
    cx = cx(:);
    sizes = cellfun(@numel, cx);
    rows = repelem((1:numel(cx))', sizes);
    cols = [];
    for i = 1:numel(cx)
        cols = [cols; double(cx{i}(:))]; %#ok<AGROW>
    end
    M = sparse(rows, cols, 1, numel(cx), N);
end


function [bestOS, bestRef, refMatched] = MatchOS(pred, refC, N)
    [Pm, Ps] = ToSparseLocal(pred, N);
    [Bm, Bs] = ToSparseLocal(refC, N);
    inter = full(Pm * Bm');
    OS = (inter .^ 2) ./ (Ps * Bs');
    [bestOS, bestRef] = max(OS, [], 2);
    refMatched = (max(OS, [], 1) >= 0.20)';
end


function v = Coherence(c, Asim, ann)
    c = double(c(:));
    m = c(ann(c));
    n = numel(m);
    if n < 2
        v = NaN;
        return;
    end
    S = Asim(m, m);
    v = full(sum(S(:))) / (n * (n - 1));
end


function c = RandomConnected(s, nbr, deg, N)
    cand = find(deg > 0);
    best = [];
    for attempt = 1:50
        seed = cand(randi(numel(cand)));
        inMask = false(N, 1);
        frMask = false(N, 1);
        inMask(seed) = true;
        frMask(nbr{seed}) = true;
        frMask(inMask) = false;
        cnt = 1;
        while cnt < s
            fr = find(frMask);
            if isempty(fr)
                break;
            end
            v = fr(randi(numel(fr)));
            inMask(v) = true;
            cnt = cnt + 1;
            frMask(nbr{v}) = true;
            frMask(inMask) = false;
        end
        c = find(inMask)';
        if cnt == s
            return;
        end
        if numel(c) > numel(best)
            best = c;
        end
    end
    c = best;
end


function names = ReadTermNames(oboFile)
    lines = strtrim(splitlines(string(fileread(oboFile))));
    names = containers.Map('KeyType', 'char', 'ValueType', 'char');
    curId = "";
    inTerm = false;
    for k = 1:numel(lines)
        L = lines(k);
        if L == "[Term]"
            inTerm = true;
            curId = "";
        elseif startsWith(L, "[")
            inTerm = false;
        elseif inTerm && startsWith(L, "id: ")
            curId = extractAfter(L, "id: ");
        elseif inTerm && startsWith(L, "name: ") && curId ~= ""
            names(char(curId)) = char(extractAfter(L, "name: "));
        end
    end
end


function anc = AncestorSets(GO)
% anc{t}: indices of term t and all its is_a / part_of ancestors
    nT = numel(GO.ID);
    anc = cell(nT, 1);
    done = false(nT, 1);
    for t = 1:nT
        visit(t);
    end

    function visit(t)
        if done(t)
            return;
        end
        p = [GO.IsA{t}(:); GO.PartOf{t}(:)];
        a = t;
        for q = 1:numel(p)
            visit(p(q));
            a = [a; anc{p(q)}(:)]; %#ok<AGROW>
        end
        anc{t} = unique(a);
        done(t) = true;
    end
end


function WriteCaseStudy(outFile, name, runsL, refC, labels, A, Ago, termSets, GO, anc, termName, nT, N, thr)

    % ---------- propagated annotations (protein x term) ----------
    rows = [];
    cols = [];
    for i = 1:N
        ids = termSets{i};
        idx = [];
        for q = 1:numel(ids)
            key = char(ids(q));
            if isKey(GO.Index, key)
                idx = [idx; anc{GO.Index(key)}(:)]; %#ok<AGROW>
            end
        end
        idx = unique(idx);
        rows = [rows; i * ones(numel(idx), 1)]; %#ok<AGROW>
        cols = [cols; idx]; %#ok<AGROW>
    end
    PT = sparse(rows, cols, 1, N, nT);
    annotated = full(sum(PT, 2)) > 0;
    Nb = sum(annotated);
    Kt = full(sum(PT(annotated, :), 1));

    % ---------- run with the median F-score ----------
    F = zeros(numel(runsL), 1);
    for r = 1:numel(runsL)
        [bestOS, ~, refMatched] = MatchOS(runsL{r}(:), refC, N);
        p = mean(bestOS >= thr);
        rc = mean(refMatched);
        F(r) = 2 * p * rc / max(p + rc, eps);
    end
    [~, rSel] = min(abs(F - median(F)));
    pred = runsL{rSel}(:);
    [bestOS, bestRef] = MatchOS(pred, refC, N);
    s = cellfun(@numel, pred);

    dens = zeros(numel(pred), 1);
    goc = zeros(numel(pred), 1);
    for q = 1:numel(pred)
        m = double(pred{q}(:));
        n = numel(m);
        dens(q) = full(sum(sum(A(m, m)))) / (n * (n - 1));
        S = Ago(m, m);
        goc(q) = full(sum(S(:))) / (n * (n - 1));
    end

    partial = find(bestOS >= thr & bestOS < 0.7 & s >= 4 & s <= 40);
    [~, o] = sort(bestOS(partial), 'descend');
    partial = partial(o(1:min(6, end)));

    unmatched = find(bestOS < thr & s >= 4 & s <= 40);
    [~, o] = sort(dens(unmatched) .* goc(unmatched), 'descend');
    unmatched = unmatched(o(1:min(6, end)));

    exact = find(bestOS >= 0.999 & s >= 4);

    fid = fopen(outFile, 'w');
    fprintf(fid, 'Case-study candidates: %s, LAMOC, run %d (F = %.4f, median over runs = %.4f)\n', ...
        name, rSel, F(rSel), median(F));
    fprintf(fid, 'Predicted complexes: %d | matched (OS>=%.2f): %d | exact (OS=1): %d\n', ...
        numel(pred), thr, sum(bestOS >= thr), numel(exact));
    fprintf(fid, 'Annotated background proteins: %d\n\n', Nb);

    fprintf(fid, '#################### PARTIALLY MATCHED (0.2 <= OS < 0.7) ####################\n');
    for q = partial(:)'
        WriteOne(fid, q);
    end
    fprintf(fid, '\n#################### UNMATCHED (OS < 0.2), ranked by density x GO ####################\n');
    for q = unmatched(:)'
        WriteOne(fid, q);
    end
    fclose(fid);
    fprintf('Case study written: %s\n', outFile);

    function WriteOne(fid, q)
        m = double(pred{q}(:))';
        rIdx = bestRef(q);
        refm = double(refC{rIdx}(:))';
        shared = intersect(m, refm);
        extra = setdiff(m, refm);
        missing = setdiff(refm, m);
        fprintf(fid, '\n------------------------------------------------------------\n');
        fprintf(fid, 'Complex #%d | size %d | density %.3f | mean GO sim %.3f\n', q, numel(m), dens(q), goc(q));
        fprintf(fid, 'Members : %s\n', strjoin(cellstr(labels(m)), ' '));
        fprintf(fid, 'Best reference #%d (size %d), OS = %.3f\n', rIdx, numel(refm), bestOS(q));
        fprintf(fid, '  shared  (%d): %s\n', numel(shared), strjoin(cellstr(labels(shared)), ' '));
        fprintf(fid, '  extra   (%d): %s\n', numel(extra), strjoin(cellstr(labels(extra)), ' '));
        fprintf(fid, '  missing (%d): %s\n', numel(missing), strjoin(cellstr(labels(missing)), ' '));
        % GO enrichment (hypergeometric, propagated annotations)
        mA = m(annotated(m));
        n = numel(mA);
        fprintf(fid, '  annotated members: %d of %d\n', n, numel(m));
        if n < 2
            return;
        end
        k = full(sum(PT(mA, :), 1));
        cand = find(k >= 2);
        pv = zeros(numel(cand), 1);
        for t = 1:numel(cand)
            pv(t) = HyperUpper(k(cand(t)), Nb, Kt(cand(t)), n);
        end
        nsName = {'BP', 'MF', 'CC'};
        for ns = 1:3
            sel = find(GO.NS(cand) == ns);
            [~, o2] = sort(pv(sel));
            sel = sel(o2(1:min(5, end)));
            for t = sel(:)'
                tid = char(GO.ID(cand(t)));
                nm = '';
                if isKey(termName, tid)
                    nm = termName(tid);
                end
                fprintf(fid, '  %s %s %-55s %2d/%2d members, %4d in network, p = %.2e\n', ...
                    nsName{ns}, tid, nm, k(cand(t)), n, Kt(cand(t)), pv(t));
            end
        end
        % which members carry the top CC term (helps to describe extra proteins)
    end
end


function p = HyperUpper(k, Nb, K, n)
% P(X >= k) for X ~ Hypergeometric(population Nb, successes K, draws n)
    x = k:min(n, K);
    if isempty(x)
        p = 0;
        return;
    end
    lc = @(a, b) gammaln(a + 1) - gammaln(b + 1) - gammaln(a - b + 1);
    lp = lc(K, x) + lc(Nb - K, n - x) - lc(Nb, n);
    p = min(1, sum(exp(lp)));
end

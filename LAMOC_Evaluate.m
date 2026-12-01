function [T, Selected] = LAMOC_Evaluate(resultFile)
% LAMOC_Evaluate
% Evaluates every run stored in one result file.
%
% Protocols (column Protocol of the output table):
%   fair             one solution per run selected by minimum normalized
%                    distance to the ideal point (no reference used),
%                    overlap score >= 0.20, predicted and reference
%                    complexes with >= 3 proteins, duplicates removed,
%                    exact MMR. Used for all LAMOC results in the paper.
%   legacy_bestF1    (matched datasets only) the protocol of the published
%                    baselines in Tables 4 and 5: proteins absent from the
%                    reference are removed from predicted complexes,
%                    Jaccard >= 0.20, and the archive solution with the
%                    highest F-score is reported.
%   legacy_idealsel  same as legacy_bestF1 but applied to the fairly
%                    selected solution, to separate the effect of the
%                    selection rule from the effect of the matching rule.
%
% Output:
%   T         table, one row per run, reference and protocol
%   Selected  struct with the complexes of the fairly selected solution
%             of every run (for case studies and size analysis)

    OS_THRESHOLD = 0.20;
    MIN_SIZE = 3;

    R = load(resultFile);
    Meta = R.Meta;
    D = Meta.Dataset;

    Sppi = load(D.ProteinFile, 'ProteinLabel');
    ProteinLabel = LAMOC_NormalizeLabels(Sppi.ProteinLabel);
    N = numel(ProteinLabel);

    refs = cell(numel(D.Refs), 1);
    for k = 1:numel(D.Refs)
        refs{k} = LAMOC_LoadReference(D, k, ProteinLabel, MIN_SIZE);
        CheckSameNetwork(D, D.Refs(k));
    end

    MaxRun = numel(R.ResultsGroup);
    rows = {};

    Selected.Dataset = D.Name;
    Selected.Variant = Meta.Variant.Name;
    Selected.Tag = Meta.Tag;
    Selected.ProteinLabel = ProteinLabel;
    Selected.Complexes = cell(MaxRun, 1);
    Selected.Obj = zeros(MaxRun, 2);

    for r = 1:MaxRun

        Res = R.ResultsGroup(r).Results;
        archive = Res.FinalNearParetoOptimalSet;
        L = numel(archive);

        objs = zeros(L, 2);
        for s = 1:L
            objs(s, :) = double(archive(s).Obj(1:2));
        end

        sel = SelectByNormalizedIdealDistance(objs);
        selComplexes = archive(sel).CmplxID;

        Selected.Complexes{r} = FilterAndDeduplicate(selComplexes, MIN_SIZE, N);
        Selected.Obj(r, :) = objs(sel, :);

        runTime = GetField(Res.Meta, 'RunTimeSeconds', NaN);
        memMB = GetField(Res.Meta, 'MemUsedMB', NaN);

        base = {D.Name, Meta.Variant.Name, Meta.Tag, r, L, sel, objs(sel,1), objs(sel,2), runTime, memMB};

        for k = 1:numel(refs)

            % ---------------- fair ----------------
            m = EvaluateFair(selComplexes, refs{k}.Complexes, N, OS_THRESHOLD, MIN_SIZE);
            rows(end+1, :) = [base, {refs{k}.Name, 'fair'}, MetricCells(m)]; %#ok<AGROW>

            % ---------------- legacy ----------------
            if ~isempty(refs{k}.Legacy)
                Lg = refs{k}.Legacy;

                F = zeros(L, 1);
                ms = cell(L, 1);
                for s = 1:L
                    ms{s} = EvaluateLegacy(archive(s).CmplxID, Lg, OS_THRESHOLD);
                    F(s) = ms{s}.F1;
                end
                [~, best] = max(F);
                rows(end+1, :) = [base(1:4), {L, best, objs(best,1), objs(best,2), runTime, memMB}, ...
                    {refs{k}.Name, 'legacy_bestF1'}, MetricCells(ms{best})]; %#ok<AGROW>
                rows(end+1, :) = [base, {refs{k}.Name, 'legacy_idealsel'}, MetricCells(ms{sel})]; %#ok<AGROW>
            end
        end
    end

    names = {'Dataset', 'Variant', 'Tag', 'Run', 'ArchiveSize', 'SelectedIndex', ...
             'Obj1', 'Obj2', 'RunTimeSec', 'MemUsedMB', 'Reference', 'Protocol', ...
             'Total', 'Coverage', 'TP', 'Precision', 'Recall', 'F1', 'MMR', ...
             'MeanSize', 'MedianSize', 'FracSize3', 'MaxSize', 'NumReference'};

    T = cell2table(rows, 'VariableNames', names);
end


% =====================================================================
% Selection
% =====================================================================
function idx = SelectByNormalizedIdealDistance(objectives)
% Same rule as in the earlier fair evaluation scripts.
    objMin = min(objectives, [], 1);
    objMax = max(objectives, [], 1);
    objRange = objMax - objMin;

    normalized = zeros(size(objectives));
    varying = objRange > max(eps(objMax), 1e-12);
    normalized(:, varying) = (objectives(:, varying) - objMin(varying)) ./ objRange(varying);

    dist = sqrt(sum(normalized.^2, 2));
    cand = find(abs(dist - min(dist)) <= 1e-12);

    if numel(cand) > 1
        s = sum(normalized(cand, :), 2);
        cand = cand(abs(s - min(s)) <= 1e-12);
    end

    idx = cand(1);
end


% =====================================================================
% Fair protocol
% =====================================================================
function m = EvaluateFair(predRaw, refComplexes, N, osThr, minSize)

    pred = FilterAndDeduplicate(predRaw, minSize, N);

    P = numel(pred);
    B = numel(refComplexes);

    m = EmptyMetrics();
    m.NumReference = B;

    if P == 0 || B == 0
        return;
    end

    [Pmat, Psizes] = ToSparse(pred, N);
    [Bmat, Bsizes] = ToSparse(refComplexes, N);

    inter = full(double(Pmat) * double(Bmat)');
    OS = (inter .^ 2) ./ (Psizes * Bsizes');

    predMatched = max(OS, [], 2) >= osThr;
    refMatched = max(OS, [], 1) >= osThr;

    m.Total = P;
    m.Coverage = nnz(any(Pmat, 1));
    m.TP = sum(predMatched);
    m.Precision = m.TP / P;
    m.Recall = sum(refMatched) / B;
    m.F1 = HarmonicMean(m.Precision, m.Recall);

    pairs = matchpairs(OS, 0, 'max');
    if isempty(pairs)
        m.MMR = 0;
    else
        m.MMR = sum(OS(sub2ind(size(OS), pairs(:,1), pairs(:,2)))) / B;
    end

    m.MeanSize = mean(Psizes);
    m.MedianSize = median(Psizes);
    m.FracSize3 = mean(Psizes == 3);
    m.MaxSize = max(Psizes);
end


% =====================================================================
% Legacy protocol (identical to compute_validation_OS / clean_complexes
% of the earlier Compute_ValidationMeasures_FinalGenerations.m)
% =====================================================================
function m = EvaluateLegacy(predRaw, Lg, thr)

    known = Lg.KnownProteins;
    nKnown = numel(known);

    comms = {};
    for i = 1:numel(predRaw)
        c = unique(double(predRaw{i}(:)))';
        c = c(c >= 1 & c <= nKnown);
        c = c(known(c) ~= -1);
        if ~isempty(c)
            comms{end+1} = c; %#ok<AGROW>
        end
    end

    gold = Lg.GoldSets;
    nPred = numel(comms);
    nGold = numel(gold);

    predFlag = false(1, nPred);
    goldFlag = false(1, nGold);

    for p = 1:nPred
        for g = 1:nGold
            inter = numel(intersect(comms{p}, gold{g}));
            uni = numel(union(comms{p}, gold{g}));
            if uni > 0 && inter / uni >= thr
                predFlag(p) = true;
                goldFlag(g) = true;
            end
        end
    end

    m = EmptyMetrics();
    m.NumReference = nGold;
    m.Total = nPred;
    m.TP = sum(predFlag);
    if nPred > 0
        m.Precision = m.TP / nPred;
    end
    if nGold > 0
        m.Recall = sum(goldFlag) / nGold;
    end
    if m.Precision > 0 && m.Recall > 0
        m.F1 = HarmonicMean(m.Precision, m.Recall);
    end
    m.MMR = NaN;

    if nPred > 0
        sz = cellfun(@numel, comms);
        m.Coverage = numel(unique([comms{:}]));
        m.MeanSize = mean(sz);
        m.MedianSize = median(sz);
        m.FracSize3 = mean(sz == 3);
        m.MaxSize = max(sz);
    end
end


% =====================================================================
% Helpers
% =====================================================================
function out = FilterAndDeduplicate(cx, minSize, N)
    out = {};
    seen = containers.Map('KeyType', 'char', 'ValueType', 'logical');
    for i = 1:numel(cx)
        c = unique(double(cx{i}(:)))';
        c = c(c >= 1 & c <= N);
        if numel(c) < minSize
            continue;
        end
        key = sprintf('%d,', c);
        if ~isKey(seen, key)
            seen(key) = true;
            out{end+1} = c; %#ok<AGROW>
        end
    end
end


function [M, sizes] = ToSparse(cx, N)
    n = numel(cx);
    sizes = cellfun(@numel, cx(:));
    rows = repelem((1:n)', sizes);
    cols = [cx{:}]';
    M = sparse(rows, cols, true, n, N);
end


function f = HarmonicMean(p, r)
    if p + r == 0
        f = 0;
    else
        f = 2 * p * r / (p + r);
    end
end


function m = EmptyMetrics()
    m = struct('Total', 0, 'Coverage', 0, 'TP', 0, 'Precision', 0, 'Recall', 0, ...
        'F1', 0, 'MMR', 0, 'MeanSize', NaN, 'MedianSize', NaN, 'FracSize3', NaN, ...
        'MaxSize', NaN, 'NumReference', 0);
end


function c = MetricCells(m)
    c = {m.Total, m.Coverage, m.TP, m.Precision, m.Recall, m.F1, m.MMR, ...
         m.MeanSize, m.MedianSize, m.FracSize3, m.MaxSize, m.NumReference};
end


function v = GetField(s, name, default)
    if isfield(s, name)
        v = s.(name);
    else
        v = default;
    end
end


function CheckSameNetwork(D, R)
% The legacy MIPS evaluation of Collins-PM takes KnownProteins from
% 5-Collins.mat while the run uses 4-Collins.mat. This is only valid if
% both files describe the same network in the same protein order.
    if isempty(R.KnownFile) || strcmp(R.KnownFile, D.ProteinFile)
        return;
    end
    A = load(D.ProteinFile, 'A', 'ProteinLabel');
    B = load(R.KnownFile, 'A', 'ProteinLabel');
    same = isequal(LAMOC_NormalizeLabels(A.ProteinLabel), LAMOC_NormalizeLabels(B.ProteinLabel)) && ...
           isequal(sparse(double(A.A)), sparse(double(B.A)));
    if ~same
        error(['%s and %s are not the same network. The %s reference cannot be ' ...
               'evaluated on runs of %s.'], D.ProteinFile, R.KnownFile, R.Name, D.Name);
    end
end

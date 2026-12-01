function [ProteinNames, termSets, stats] = GO_ExtractAnnotations(ProteinFile, gafFile, opts)
% GO_ExtractAnnotations
% Collects the GO terms of every protein of a PPI network from a GAF file.
%
% Protein matching is the same as in the earlier
% Extract_GO_Terms_From_GAF_For_Proteins.m: a GAF row is assigned to a
% network protein when the protein label equals the DB object ID (col 2),
% the symbol (col 3), the object name (col 10) or one of the synonyms
% (col 11).
%
% Changes compared with the earlier code:
%   * columns are split without collapsing empty fields, so every column
%     keeps its GAF position;
%   * rows whose qualifier (col 4) contains NOT are removed, because they
%     state that the protein is NOT associated with the term;
%   * only the requested aspects (col 9: P, F, C) are kept;
%   * optional evidence codes (col 7) can be excluded.
%
% opts.Aspects          cell, default {'P','F','C'}
% opts.ExcludeNOT       logical, default true
% opts.ExcludeEvidence  cell of evidence codes, default {}

    if nargin < 3, opts = struct(); end
    if ~isfield(opts, 'Aspects'),         opts.Aspects = {'P', 'F', 'C'}; end
    if ~isfield(opts, 'ExcludeNOT'),      opts.ExcludeNOT = true; end
    if ~isfield(opts, 'ExcludeEvidence'), opts.ExcludeEvidence = {}; end

    S = load(ProteinFile, 'ProteinLabel');
    if ~isfield(S, 'ProteinLabel')
        error('ProteinFile must contain ProteinLabel: %s', ProteinFile);
    end

    ProteinNames = LAMOC_NormalizeLabels(S.ProteinLabel);
    N = numel(ProteinNames);

    nameToIdx = containers.Map('KeyType', 'char', 'ValueType', 'double');
    for i = 1:N
        key = char(ProteinNames(i));
        if ~isempty(key) && ~isKey(nameToIdx, key)
            nameToIdx(key) = i;
        end
    end

    fid = fopen(gafFile, 'r');
    if fid == -1
        error('Cannot open GAF file: %s', gafFile);
    end
    cleaner = onCleanup(@() fclose(fid));

    collected = cell(N, 1);
    for i = 1:N
        collected{i} = strings(0, 1);
    end

    stats.Lines = 0;
    stats.RowsNOTRemoved = 0;
    stats.RowsAspectRemoved = 0;
    stats.RowsEvidenceRemoved = 0;
    stats.RowsMatched = 0;
    stats.GAFHeader = strings(0, 1);   % release information for the paper

    while true
        tline = fgetl(fid);
        if ~ischar(tline)
            break;
        end

        stats.Lines = stats.Lines + 1;

        if isempty(tline)
            continue;
        end

        if tline(1) == '!'
            if numel(stats.GAFHeader) < 30
                stats.GAFHeader(end+1, 1) = string(tline);
            end
            continue;
        end

        cols = strsplit(tline, '\t', 'CollapseDelimiters', false);

        if numel(cols) < 9
            continue;
        end

        if opts.ExcludeNOT && contains(upper(cols{4}), 'NOT')
            stats.RowsNOTRemoved = stats.RowsNOTRemoved + 1;
            continue;
        end

        if ~any(strcmp(strtrim(cols{9}), opts.Aspects))
            stats.RowsAspectRemoved = stats.RowsAspectRemoved + 1;
            continue;
        end

        if ~isempty(opts.ExcludeEvidence) && any(strcmp(strtrim(cols{7}), opts.ExcludeEvidence))
            stats.RowsEvidenceRemoved = stats.RowsEvidenceRemoved + 1;
            continue;
        end

        goTerm = upper(strtrim(string(cols{5})));
        if goTerm == ""
            continue;
        end

        cand = strings(0, 1);
        if ~isempty(cols{2}), cand(end+1, 1) = string(cols{2}); end
        if ~isempty(cols{3}), cand(end+1, 1) = string(cols{3}); end
        if numel(cols) >= 10 && ~isempty(cols{10}), cand(end+1, 1) = string(cols{10}); end
        if numel(cols) >= 11 && ~isempty(cols{11})
            cand = [cand; string(strsplit(cols{11}, '|'))']; %#ok<AGROW>
        end
        cand = unique(upper(strtrim(cand)));
        cand(cand == "") = [];

        matched = false;
        for c = 1:numel(cand)
            key = char(cand(c));
            if isKey(nameToIdx, key)
                idx = nameToIdx(key);
                collected{idx}(end+1, 1) = goTerm;
                matched = true;
            end
        end

        if matched
            stats.RowsMatched = stats.RowsMatched + 1;
        end
    end

    termSets = cell(N, 1);
    for i = 1:N
        termSets{i} = unique(collected{i});
    end

    stats.N = N;
    stats.AnnotatedProteins = sum(~cellfun(@isempty, termSets));
    stats.Options = opts;

    fprintf('GAF rows read: %d | matched: %d | NOT removed: %d | other aspects removed: %d\n', ...
        stats.Lines, stats.RowsMatched, stats.RowsNOTRemoved, stats.RowsAspectRemoved);
    fprintf('Annotated proteins: %d / %d\n', stats.AnnotatedProteins, N);
end

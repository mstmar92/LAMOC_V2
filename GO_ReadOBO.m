function GO = GO_ReadOBO(oboFile)
% GO_ReadOBO
% Reads go-basic.obo for Wang semantic similarity.
%
% Kept for each non-obsolete term:
%   GO.ID      term identifier (string)
%   GO.NS      namespace: 1 = BP, 2 = MF, 3 = CC
%   GO.IsA     indices of is_a parents
%   GO.PartOf  indices of part_of parents
%   GO.Index   containers.Map from identifier to index; alt_id entries
%              point to their primary term, so annotations that use a
%              secondary identifier are not lost
%
% Obsolete terms are excluded, as in the earlier Read_GO_OBO_Wang.m.

    if ~exist(oboFile, 'file')
        error('OBO file not found: %s', oboFile);
    end

    lines = strtrim(splitlines(string(fileread(oboFile))));

    maxTerms = sum(lines == "[Term]");

    ids   = strings(maxTerms, 1);
    ns    = zeros(maxTerms, 1, 'uint8');
    obs   = false(maxTerms, 1);
    isaP  = cell(maxTerms, 1);
    partP = cell(maxTerms, 1);
    alts  = cell(maxTerms, 1);

    t = 0;
    inTerm = false;

    for k = 1:numel(lines)

        L = lines(k);

        if L == "[Term]"
            t = t + 1;
            inTerm = true;
            isaP{t}  = strings(0, 1);
            partP{t} = strings(0, 1);
            alts{t}  = strings(0, 1);

        elseif startsWith(L, "[")
            % [Typedef] or any other stanza ends the current term
            inTerm = false;

        elseif inTerm

            if startsWith(L, "id: ")
                ids(t) = extractAfter(L, "id: ");

            elseif startsWith(L, "namespace: ")
                v = extractAfter(L, "namespace: ");
                if v == "biological_process"
                    ns(t) = 1;
                elseif v == "molecular_function"
                    ns(t) = 2;
                elseif v == "cellular_component"
                    ns(t) = 3;
                end

            elseif startsWith(L, "alt_id: ")
                alts{t}(end+1, 1) = extractAfter(L, "alt_id: ");

            elseif startsWith(L, "is_a: ")
                p = split(extractAfter(L, "is_a: "));
                isaP{t}(end+1, 1) = p(1);

            elseif startsWith(L, "relationship: part_of ")
                p = split(extractAfter(L, "relationship: part_of "));
                partP{t}(end+1, 1) = p(1);

            elseif startsWith(L, "is_obsolete: true")
                obs(t) = true;
            end
        end
    end

    keep = ~obs(1:t) & ids(1:t) ~= "" & ns(1:t) > 0;
    keepIdx = find(keep);

    GO.ID = ids(keepIdx);
    GO.NS = ns(keepIdx);

    nT = numel(keepIdx);

    GO.Index = containers.Map('KeyType', 'char', 'ValueType', 'double');
    for i = 1:nT
        GO.Index(char(GO.ID(i))) = i;
    end

    % alt_id -> primary term (only if the alt_id is not itself a primary id)
    numAlt = 0;
    for i = 1:nT
        a = alts{keepIdx(i)};
        for q = 1:numel(a)
            key = char(a(q));
            if ~isKey(GO.Index, key)
                GO.Index(key) = i;
                numAlt = numAlt + 1;
            end
        end
    end

    % Parent identifiers -> indices (parents outside the kept set are dropped)
    GO.IsA = cell(nT, 1);
    GO.PartOf = cell(nT, 1);

    for i = 1:nT
        GO.IsA{i}    = IdsToIdx(isaP{keepIdx(i)}, GO.Index);
        GO.PartOf{i} = IdsToIdx(partP{keepIdx(i)}, GO.Index);
    end

    GO.NumAltIds = numAlt;

    % Release of the ontology (for the Methods and Data availability text)
    dv = lines(startsWith(lines, "data-version:"));
    if isempty(dv)
        GO.DataVersion = "";
    else
        GO.DataVersion = strtrim(extractAfter(dv(1), "data-version:"));
    end
    GO.File = oboFile;

    fprintf('GO OBO loaded (%s): %d terms (BP %d, MF %d, CC %d), %d alt_ids mapped\n', ...
        GO.DataVersion, nT, sum(GO.NS == 1), sum(GO.NS == 2), sum(GO.NS == 3), numAlt);
end


function idx = IdsToIdx(idList, indexMap)
    idx = zeros(numel(idList), 1);
    n = 0;
    for q = 1:numel(idList)
        key = char(idList(q));
        if isKey(indexMap, key)
            n = n + 1;
            idx(n) = indexMap(key);
        end
    end
    idx = unique(idx(1:n));
end

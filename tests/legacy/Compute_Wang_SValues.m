function SMap = Compute_Wang_SValues(termID, GO, wIsA, wPartOf, memo)
% Compute_Wang_SValues
% Computes Wang semantic contribution S-values for one GO term.
%
% S(termID) = 1
% Ancestor contribution:
%   parent contribution = child contribution * edge_weight
% If an ancestor is reached through multiple paths, keep maximum value.
%
% Inputs:
%   termID  : GO term string, e.g. "GO:0008150"
%   GO      : struct from Read_GO_OBO_Wang
%   wIsA    : weight for is_a relation, usually 0.8
%   wPartOf : weight for part_of relation, usually 0.6
%   memo    : containers.Map used for caching
%
% Output:
%   SMap    : containers.Map ancestorTerm -> S-value

    termID = char(termID);

    if isKey(memo, termID)
        SMap = memo(termID);
        return;
    end

    SMap = containers.Map('KeyType','char','ValueType','double');

    if ~isKey(GO.TermIndex, termID)
        memo(termID) = SMap;
        return;
    end

    idx = GO.TermIndex(termID);

    % Self contribution
    SMap(termID) = 1.0;

    % Parents with weights
    parents = strings(0,1);
    weights = [];

    isaParents = GO.IsAParents{idx};
    for i = 1:numel(isaParents)
        p = isaParents(i);
        if p ~= ""
            parents(end+1,1) = p;
            weights(end+1,1) = wIsA;
        end
    end

    partParents = GO.PartOfParents{idx};
    for i = 1:numel(partParents)
        p = partParents(i);
        if p ~= ""
            parents(end+1,1) = p;
            weights(end+1,1) = wPartOf;
        end
    end

    % Recursively compute parent S-values
    for pIdx = 1:numel(parents)

        parentID = char(parents(pIdx));
        edgeWeight = weights(pIdx);

        parentS = Compute_Wang_SValues(parentID, GO, wIsA, wPartOf, memo);
        parentKeys = parentS.keys;

        for k = 1:numel(parentKeys)
            anc = parentKeys{k};
            val = edgeWeight * parentS(anc);

            if isKey(SMap, anc)
                if val > SMap(anc)
                    SMap(anc) = val;
                end
            else
                SMap(anc) = val;
            end
        end
    end

    memo(termID) = SMap;
end
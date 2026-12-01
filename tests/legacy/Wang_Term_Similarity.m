function sim = Wang_Term_Similarity(term1, term2, GO, wIsA, wPartOf, memo)
% Wang_Term_Similarity
% Computes Wang semantic similarity between two GO terms.
%
% sim = sum_{t in common ancestors} (S1(t)+S2(t)) / ...
%       (sum_{t in ancestors1} S1(t) + sum_{t in ancestors2} S2(t))

    term1 = char(term1);
    term2 = char(term2);

    if strcmp(term1, term2)
        sim = 1.0;
        return;
    end

    if ~isKey(GO.TermIndex, term1) || ~isKey(GO.TermIndex, term2)
        sim = 0;
        return;
    end

    % Optional: avoid comparing terms from different GO namespaces
    ns1 = GO.Namespace(GO.TermIndex(term1));
    ns2 = GO.Namespace(GO.TermIndex(term2));

    if ns1 ~= ns2
        sim = 0;
        return;
    end

    S1 = Compute_Wang_SValues(term1, GO, wIsA, wPartOf, memo);
    S2 = Compute_Wang_SValues(term2, GO, wIsA, wPartOf, memo);

    keys1 = S1.keys;
    keys2 = S2.keys;

    commonKeys = intersect(keys1, keys2);

    numerator = 0;
    for i = 1:numel(commonKeys)
        k = commonKeys{i};
        numerator = numerator + S1(k) + S2(k);
    end

    denominator = 0;

    for i = 1:numel(keys1)
        denominator = denominator + S1(keys1{i});
    end

    for i = 1:numel(keys2)
        denominator = denominator + S2(keys2{i});
    end

    if denominator == 0
        sim = 0;
    else
        sim = numerator / denominator;
    end
end
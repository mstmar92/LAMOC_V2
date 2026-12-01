function sim = Get_Wang_Term_Similarity_Cached(term1, term2, GO, wIsA, wPartOf, memo, termSimCache)
% Cached Wang term-term similarity.

    term1 = char(term1);
    term2 = char(term2);

    if strcmp(term1, term2)
        sim = 1.0;
        return;
    end

    % Make symmetric cache key
    if strcmp(term1, term2) < 0
        key = [term1 '|' term2];
    else
        key = [term2 '|' term1];
    end

    if isKey(termSimCache, key)
        sim = termSimCache(key);
        return;
    end

    sim = Wang_Term_Similarity(term1, term2, GO, wIsA, wPartOf, memo);

    termSimCache(key) = sim;
end
function sim = Wang_Protein_Similarity_BMA_Cached(termsA, termsB, GO, wIsA, wPartOf, memo, termSimCache)
% Wang protein similarity using BMA with cached term-term similarities.

    termsA = string(termsA);
    termsB = string(termsB);

    termsA = unique(termsA(termsA ~= ""));
    termsB = unique(termsB(termsB ~= ""));

    if isempty(termsA) || isempty(termsB)
        sim = 0;
        return;
    end

    bestA = zeros(numel(termsA), 1);

    for i = 1:numel(termsA)
        maxSim = 0;

        for j = 1:numel(termsB)
            s = Get_Wang_Term_Similarity_Cached( ...
                termsA(i), termsB(j), GO, wIsA, wPartOf, memo, termSimCache);

            if s > maxSim
                maxSim = s;
            end
        end

        bestA(i) = maxSim;
    end

    bestB = zeros(numel(termsB), 1);

    for j = 1:numel(termsB)
        maxSim = 0;

        for i = 1:numel(termsA)
            s = Get_Wang_Term_Similarity_Cached( ...
                termsB(j), termsA(i), GO, wIsA, wPartOf, memo, termSimCache);

            if s > maxSim
                maxSim = s;
            end
        end

        bestB(j) = maxSim;
    end

    sim = (mean(bestA) + mean(bestB)) / 2;
end
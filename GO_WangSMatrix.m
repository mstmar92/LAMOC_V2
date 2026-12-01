function S = GO_WangSMatrix(GO, termIdx, wIsA, wPartOf)
% GO_WangSMatrix
% Wang S-values of a list of GO terms (Wang et al., 2007).
%
%   S(k, a) = contribution of ancestor a to term termIdx(k)
%
% S(term, term) = 1. For a parent reached through an edge of weight w,
% the contribution is w times the child's contribution. When an ancestor
% is reachable through several paths, the maximum contribution is kept.
% This is the same rule as the earlier Compute_Wang_SValues.m.

    nT = numel(GO.ID);

    memoAnc = cell(nT, 1);
    memoVal = cell(nT, 1);
    done = false(nT, 1);

    K = numel(termIdx);
    rowC = cell(K, 1);
    colC = cell(K, 1);
    valC = cell(K, 1);

    for k = 1:K
        t = termIdx(k);
        compute(t);
        a = memoAnc{t};
        rowC{k} = k * ones(numel(a), 1);
        colC{k} = a;
        valC{k} = memoVal{t};
    end

    S = sparse(vertcat(rowC{:}), vertcat(colC{:}), vertcat(valC{:}), K, nT);


    function compute(t)
        if done(t)
            return;
        end

        anc = t;
        val = 1;

        parents = [GO.IsA{t}(:); GO.PartOf{t}(:)];
        weights = [wIsA * ones(numel(GO.IsA{t}), 1); ...
                   wPartOf * ones(numel(GO.PartOf{t}), 1)];

        for q = 1:numel(parents)
            p = parents(q);
            compute(p);
            anc = [anc; memoAnc{p}]; %#ok<AGROW>
            val = [val; weights(q) * memoVal{p}]; %#ok<AGROW>
        end

        [u, ~, ic] = unique(anc);
        memoAnc{t} = u;
        memoVal{t} = accumarray(ic, val, [], @max);
        done(t) = true;
    end
end

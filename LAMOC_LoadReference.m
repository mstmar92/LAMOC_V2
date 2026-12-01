function Ref = LAMOC_LoadReference(D, k, ProteinLabel, minSize)
% LAMOC_LoadReference
% Loads reference complex set k of dataset D and maps it to network
% protein indices.
%
% Output:
%   Ref.Name        reference name
%   Ref.Complexes   cell of index vectors with at least minSize proteins
%                   (used by the fair protocol)
%   Ref.Legacy      only for 'mat' references: the fields used by the
%                   legacy protocol of the published baselines
%                   (KnownProteins, golden complexes as stored)

    R = D.Refs(k);
    N = numel(ProteinLabel);

    Ref.Name = R.Name;
    Ref.Legacy = [];

    if ~exist(R.File, 'file')
        error('Reference file not found: %s', R.File);
    end

    switch R.Type

        case 'txt'
            names = ReadComplexTxt(R.File);
            map = containers.Map('KeyType', 'char', 'ValueType', 'double');
            for i = 1:N
                key = char(ProteinLabel(i));
                if ~isempty(key) && ~isKey(map, key)
                    map(key) = i;
                end
            end
            cx = {};
            for c = 1:numel(names)
                idx = [];
                for q = 1:numel(names{c})
                    key = char(names{c}(q));
                    if isKey(map, key)
                        idx(end+1) = map(key); %#ok<AGROW>
                    end
                end
                idx = unique(idx);
                if numel(idx) >= minSize
                    cx{end+1} = idx; %#ok<AGROW>
                end
            end
            Ref.Complexes = cx;

        case 'mat'
            S = load(R.File, 'NumberOfKnownProteinsInComplexes', ...
                'NumberOfProteinsInComplexes', 'ComplexProteinLabel');

            golden = find(S.NumberOfKnownProteinsInComplexes > 0);
            goldSets = cell(1, numel(golden));
            for g = 1:numel(golden)
                gi = golden(g);
                gs = S.ComplexProteinLabel(gi, 1:S.NumberOfProteinsInComplexes(gi));
                gs = double(gs(gs ~= -1));
                goldSets{g} = unique(gs(gs >= 1 & gs <= N));
            end

            % Fair protocol: golden complexes with at least minSize mapped proteins
            sizes = cellfun(@numel, goldSets);
            Ref.Complexes = goldSets(sizes >= minSize);

            % Legacy protocol: exactly as in the earlier evaluation code
            Ref.Legacy.GoldSets = goldSets;
            Ref.Legacy.KnownProteins = LoadKnownProteins(R.KnownFile, D.Name);

        otherwise
            error('Unknown reference type: %s', R.Type);
    end
end


function complexes = ReadComplexTxt(fileName)
% One complex per line, protein names separated by white space.
    complexes = {};
    lines = splitlines(string(fileread(fileName)));
    for i = 1:numel(lines)
        L = strtrim(lines(i));
        if L == "" || startsWith(L, "#")
            continue;
        end
        tok = upper(strtrim(split(L)));
        tok(tok == "") = [];
        if ~isempty(tok)
            complexes{end+1} = unique(tok, 'stable'); %#ok<AGROW>
        end
    end
end


function K = LoadKnownProteins(knownFile, datasetName)
    S = load(knownFile);
    if isfield(S, 'KnownProteins')
        K = S.KnownProteins;
        return;
    end
    % Yeast-D2: KnownProteins was kept in a separate file in the earlier code
    alt = fullfile(LAMOC_Root(), 'DataSets', 'Protein', 'KnownProteinD2.mat');
    if strcmp(datasetName, 'Yeast-D2') && exist(alt, 'file')
        S = load(alt, 'KnownProteins');
        K = S.KnownProteins;
        return;
    end
    error('KnownProteins not found in %s', knownFile);
end

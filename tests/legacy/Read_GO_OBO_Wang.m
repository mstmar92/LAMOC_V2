function GO = Read_GO_OBO_Wang(oboFile)
% Read_GO_OBO_Wang
% Reads Gene Ontology OBO file and extracts:
%   - GO term IDs
%   - namespace: biological_process / molecular_function / cellular_component
%   - parents through is_a
%   - parents through part_of
%
% Output:
%   GO.TermIDs
%   GO.Namespace
%   GO.IsAParents
%   GO.PartOfParents
%   GO.TermIndex

    fid = fopen(oboFile, 'r');

    if fid == -1
        error('Cannot open OBO file: %s', oboFile);
    end

    TermIDs = strings(0,1);
    Namespace = strings(0,1);
    IsAParents = {};
    PartOfParents = {};

    currentID = "";
    currentNamespace = "";
    currentIsA = strings(0,1);
    currentPartOf = strings(0,1);
    inTerm = false;
    isObsolete = false;

    while ~feof(fid)

        line = strtrim(string(fgetl(fid)));

        if line == "[Term]"

            % Save previous term
            if inTerm && currentID ~= "" && ~isObsolete
                TermIDs(end+1,1) = currentID;
                Namespace(end+1,1) = currentNamespace;
                IsAParents{end+1,1} = currentIsA;
                PartOfParents{end+1,1} = currentPartOf;
            end

            % Start new term
            inTerm = true;
            isObsolete = false;
            currentID = "";
            currentNamespace = "";
            currentIsA = strings(0,1);
            currentPartOf = strings(0,1);

        elseif line == "[Typedef]"

            % Save last term before typedef section
            if inTerm && currentID ~= "" && ~isObsolete
                TermIDs(end+1,1) = currentID;
                Namespace(end+1,1) = currentNamespace;
                IsAParents{end+1,1} = currentIsA;
                PartOfParents{end+1,1} = currentPartOf;
            end

            inTerm = false;

        elseif inTerm

            if startsWith(line, "id: ")
                currentID = extractAfter(line, "id: ");

            elseif startsWith(line, "namespace: ")
                currentNamespace = extractAfter(line, "namespace: ");

            elseif startsWith(line, "is_a: ")
                tmp = extractAfter(line, "is_a: ");
                parts = split(tmp);
                parentID = parts(1);
                currentIsA(end+1,1) = parentID;

            elseif startsWith(line, "relationship: part_of ")
                tmp = extractAfter(line, "relationship: part_of ");
                parts = split(tmp);
                parentID = parts(1);
                currentPartOf(end+1,1) = parentID;

            elseif startsWith(line, "is_obsolete: true")
                isObsolete = true;
            end
        end
    end

    % Save final term
    if inTerm && currentID ~= "" && ~isObsolete
        TermIDs(end+1,1) = currentID;
        Namespace(end+1,1) = currentNamespace;
        IsAParents{end+1,1} = currentIsA;
        PartOfParents{end+1,1} = currentPartOf;
    end

    fclose(fid);

    % Build index map
    TermIndex = containers.Map('KeyType','char','ValueType','double');

    for i = 1:numel(TermIDs)
        TermIndex(char(TermIDs(i))) = i;
    end

    GO.TermIDs = TermIDs;
    GO.Namespace = Namespace;
    GO.IsAParents = IsAParents;
    GO.PartOfParents = PartOfParents;
    GO.TermIndex = TermIndex;

    fprintf('GO OBO loaded.\n');
    fprintf('Terms: %d\n', numel(TermIDs));
    fprintf('biological_process: %d\n', sum(Namespace == "biological_process"));
    fprintf('molecular_function: %d\n', sum(Namespace == "molecular_function"));
    fprintf('cellular_component: %d\n', sum(Namespace == "cellular_component"));
end
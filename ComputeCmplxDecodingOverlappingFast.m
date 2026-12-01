function commsNodes = ComputeCmplxDecodingOverlappingFast(chromosome, ProteinLabelPairs)
% ComputeCmplxDecodingOverlappingFast
% Decodes an edge-based chromosome into overlapping node communities.
%
% Each gene represents a link from edge i to another adjacent edge.
% Connected components in the edge-level graph become edge communities.
% Each edge community is then converted to a protein/node community.

    chromosome = double(chromosome);
    ProteinLabelPairs = double(ProteinLabelPairs);

    numEdges = length(chromosome);

    % ---------------------------------
    % Build edge-level graph from chromosome
    % ---------------------------------
    valid = chromosome > 0;
    src = find(valid);
    dst = chromosome(valid);

    % ---------------------------------
    % If no valid links, each edge is its own community
    % ---------------------------------
    if isempty(src)
        commsNodes = cell(1, numEdges);

        for e = 1:numEdges
            commsNodes{e} = unique(ProteinLabelPairs(e,:));
        end

        return;
    end

    % Remove invalid destination indices just in case
    keepValidDst = dst >= 1 & dst <= numEdges;
    src = src(keepValidDst);
    dst = dst(keepValidDst);

    % Remove self-links if any
    keep = (src ~= dst);
    src = src(keep);
    dst = dst(keep);

    % ---------------------------------
    % If only self-links/invalid links existed,
    % each edge becomes its own community
    % ---------------------------------
    if isempty(src)
        commsNodes = cell(1, numEdges);

        for e = 1:numEdges
            commsNodes{e} = unique(ProteinLabelPairs(e,:));
        end

        return;
    end

    % ---------------------------------
    % Create graph of edges and get connected components
    % ---------------------------------
    G = graph(src, dst, [], numEdges);
    bins = conncomp(G);

    numComms = max(bins);
    commsNodes = cell(1, numComms);

    % ---------------------------------
    % Convert edge communities to node communities
    % ---------------------------------
    for c = 1:numComms

        commEdgeIdx = find(bins == c);

        nodes = ProteinLabelPairs(commEdgeIdx, :);
        commsNodes{c} = unique(nodes(:))';
    end
end
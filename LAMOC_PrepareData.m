function Data = LAMOC_PrepareData(datasetName, goAspect)
% LAMOC_PrepareData
% Loads the PPI network and (if goAspect is not empty) the Wang GO layer
% of one dataset, with all consistency checks.
%
% goAspect: '' (no GO, TOPO), 'ALL' or 'BPMF'

    D = LAMOC_Datasets(datasetName);

    if ~exist(D.ProteinFile, 'file')
        error('Protein file not found: %s', D.ProteinFile);
    end

    Sppi = load(D.ProteinFile);

    requiredVars = {'A', 'N', 'ProteinLabelPairs', 'ProteinLabel', ...
        'NumInteractionProtein', 'MaxNumInteractionProtein', 'IndicesInteractionProtein'};

    for k = 1:numel(requiredVars)
        if ~isfield(Sppi, requiredVars{k})
            error('Protein file is missing variable %s: %s', requiredVars{k}, D.ProteinFile);
        end
    end

    Data.Dataset = D;
    Data.A_ppi = sparse(double(Sppi.A));
    Data.N = double(Sppi.N);
    Data.ProteinLabelPairs = double(Sppi.ProteinLabelPairs);
    Data.NumInteractionProtein = double(Sppi.NumInteractionProtein);
    Data.MaxNumInteractionProtein = double(Sppi.MaxNumInteractionProtein);
    Data.IndicesInteractionProtein = double(Sppi.IndicesInteractionProtein);
    Data.ProteinLabel = LAMOC_NormalizeLabels(Sppi.ProteinLabel);

    Data.GOAspect = goAspect;
    Data.GOFile = '';
    Data.GOMeta = struct();

    if isempty(goAspect)
        Data.A_go = sparse(Data.N, Data.N);
        return;
    end

    GOFile = LAMOC_GOLayerFile(datasetName, goAspect);

    if ~exist(GOFile, 'file')
        error('GO layer not found: %s\nRun Build_All_GO_Layers first.', GOFile);
    end

    Sgo = load(GOFile);

    if ~isfield(Sgo, 'wIsA') || ~isfield(Sgo, 'A_go') || ~isfield(Sgo, 'Meta')
        error('GO file is not a Wang layer built by GO_BuildWangLayer: %s', GOFile);
    end

    A_go = sparse(double(Sgo.A_go));

    if any(size(A_go) ~= size(Data.A_ppi))
        error('GO layer size does not match the PPI network: %s', GOFile);
    end

    if ~isequal(LAMOC_NormalizeLabels(Sgo.ProteinNames), Data.ProteinLabel)
        error('Protein order in the GO layer differs from the PPI file: %s', GOFile);
    end

    A_go(A_go < 0) = 0;
    A_go(1:size(A_go,1)+1:end) = 0;

    Data.A_go = A_go;
    Data.GOFile = GOFile;
    Data.GOMeta = Sgo.Meta;
end

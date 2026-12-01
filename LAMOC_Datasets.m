function D = LAMOC_Datasets(name)
% LAMOC_Datasets
% Single registry of every network used in the paper.
%
% Fields:
%   Name         dataset name used in result folders and tables
%   ProteinFile  PPI .mat file (A, N, ProteinLabel, ProteinLabelPairs, ...)
%   GAF          GO annotation file used to build the GO layer
%   Protocol     'primary' : Tables 2 and 3 (fair selection, overlap score)
%                'matched' : Tables 4 and 5 (also evaluated with the legacy
%                            protocol used by the published baselines)
%   Refs         struct array, one entry per reference complex set
%                  .Name   reference name (CYC2008, CORUM, MIPS, ...)
%                  .Type   'txt' : one complex per line, protein names
%                          'mat' : legacy Complex-*.mat file (indices)
%                  .File   reference file
%                  .KnownFile  (matched only) file holding KnownProteins
%
% Call without arguments to get the list of all dataset names.

    root = LAMOC_Root();
    P  = fullfile(root, 'DataSets', 'Protein');
    C  = fullfile(root, 'DataSets', 'Complex');
    B  = fullfile(root, 'Benchmarks');
    G  = fullfile(root, 'DataSets', 'GO');

    allNames = {'Gavin', 'Collins', 'Krogan', 'DIP-Hsapi', ...
                'Yeast-D1', 'Yeast-D2', 'Collins-PM'};

    if nargin == 0
        D = allNames;
        return;
    end

    D = struct();
    D.Name = name;

    switch name

        case 'Gavin'
            D.ProteinFile = fullfile(P, 'Gavin_FMvPCI_Files.mat');
            D.GAF = fullfile(G, 'sgd.gaf');
            D.Protocol = 'primary';
            D.Refs = MakeRef('CYC2008', 'txt', fullfile(B, 'CYC2008_complexes.txt'), '');

        case 'Collins'
            D.ProteinFile = fullfile(P, 'Collins_FMvPCI_Files.mat');
            D.GAF = fullfile(G, 'sgd.gaf');
            D.Protocol = 'primary';
            D.Refs = MakeRef('CYC2008', 'txt', fullfile(B, 'CYC2008_complexes.txt'), '');

        case 'Krogan'
            D.ProteinFile = fullfile(P, 'Krogan_FMvPCI_Files.mat');
            D.GAF = fullfile(G, 'sgd.gaf');
            D.Protocol = 'primary';
            D.Refs = MakeRef('CYC2008', 'txt', fullfile(B, 'CYC2008_complexes.txt'), '');

        case 'DIP-Hsapi'
            D.ProteinFile = fullfile(P, 'DIP-Hsapi_FMvPCI_Files_symbols.mat');
            D.GAF = fullfile(G, 'goa_human.gaf');
            D.Protocol = 'primary';
            D.Refs = MakeRef('CORUM', 'txt', fullfile(B, 'CORUM_latest_full_human_size3.txt'), '');

        case 'Yeast-D1'
            D.ProteinFile = fullfile(P, '1-Protein-Yeast-D1-Files.mat');
            D.GAF = fullfile(G, 'sgd.gaf');
            D.Protocol = 'matched';
            D.Refs = MakeRef('Complex-D1', 'mat', fullfile(C, 'Complex-D1-Files.mat'), D.ProteinFile);

        case 'Yeast-D2'
            D.ProteinFile = fullfile(P, '2-Protein-Yeast-D2-Files.mat');
            D.GAF = fullfile(G, 'sgd.gaf');
            D.Protocol = 'matched';
            % KnownProteins for Yeast-D2 was stored in a separate file in
            % the earlier code. LAMOC_LoadKnownProteins checks both.
            D.Refs = MakeRef('Complex-D2', 'mat', fullfile(C, 'Complex-D2-Files.mat'), D.ProteinFile);

        case 'Collins-PM'
            % Collins network used in the protocol-matched comparison
            % (1,622 proteins). Evaluated against CYC2008 and MIPS.
            D.ProteinFile = fullfile(P, '4-Collins.mat');
            D.GAF = fullfile(G, 'sgd.gaf');
            D.Protocol = 'matched';
            D.Refs = [ ...
                MakeRef('CYC2008', 'mat', fullfile(C, '4-CYC2008.mat'), fullfile(P, '4-Collins.mat')), ...
                MakeRef('MIPS',    'mat', fullfile(C, '5-MIPS.mat'),    fullfile(P, '5-Collins.mat'))];

        otherwise
            error('Unknown dataset: %s. Valid names: %s', name, strjoin(allNames, ', '));
    end

    D.OBO = fullfile(G, 'go-basic.obo');
end


function R = MakeRef(name, type, file, knownFile)
    R = struct('Name', name, 'Type', type, 'File', file, 'KnownFile', knownFile);
end

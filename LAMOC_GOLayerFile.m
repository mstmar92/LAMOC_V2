function f = LAMOC_GOLayerFile(datasetName, aspectTag)
% LAMOC_GOLayerFile
% Path of the Wang GO layer built by Build_All_GO_Layers.
%
% aspectTag:
%   'ALL'  : BP + MF + CC   (used by PPI_GO, MUT, REP, FULL)
%   'BPMF' : BP + MF only   (used by FULL_NOCC)

    f = fullfile(LAMOC_Root(), 'DataSets', 'GO_v2', ...
        sprintf('GO_Wang_%s_%s.mat', datasetName, aspectTag));
end

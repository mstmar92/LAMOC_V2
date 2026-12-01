function f = LAMOC_ResultFile(datasetName, variant, tag, MaxRun, Params)
% LAMOC_ResultFile
% Path of the result file of one experiment. The tag is empty for the
% main experiments and identifies the setting in the sensitivity runs.

    if isempty(tag)
        tagPart = '';
    else
        tagPart = ['_' tag];
    end

    f = fullfile(LAMOC_Root(), 'Results_v2', datasetName, variant, ...
        sprintf('LAMOC_%s_%s%s_Runs%d_Pop%d_Gen%d.mat', ...
            datasetName, variant, tagPart, MaxRun, Params.PopSize, Params.Generations));
end

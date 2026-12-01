function SavePath = LAMOC_RunExperiment(datasetName, variant, MaxRun, opts)
% LAMOC_RunExperiment
% Runs one LAMOC configuration on one dataset for MaxRun independent runs.
% This is a single-job call of LAMOC_RunBatch (same result format).
%
% Usage:
%   LAMOC_RunExperiment('Collins', 'FULL', 30)
%
%   opts.Params     parameter struct (default: LAMOC_DefaultParams)
%   opts.Tag        name of a sensitivity setting (default: '')
%   opts.Overwrite  re-run even if the result file exists (default: false)

    if nargin < 4 || isempty(opts)
        opts = struct();
    end

    Job.Dataset = datasetName;
    Job.Variant = variant;
    Job.Runs = MaxRun;
    Job.Tag = GetOpt(opts, 'Tag', '');
    Job.Params = GetOpt(opts, 'Params', LAMOC_DefaultParams());
    Job.Overwrite = GetOpt(opts, 'Overwrite', false);

    SavePaths = LAMOC_RunBatch(Job);
    SavePath = SavePaths{1};
end


function v = GetOpt(s, name, default)
    if isfield(s, name) && ~isempty(s.(name))
        v = s.(name);
    else
        v = default;
    end
end

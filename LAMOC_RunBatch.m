function SavePaths = LAMOC_RunBatch(Jobs)
% LAMOC_RunBatch
% Runs many experiments together so that all workers are busy.
%
% Jobs: struct array with fields
%   Dataset    dataset name (LAMOC_Datasets)
%   Variant    variant name (LAMOC_VariantFlags)
%   Runs       number of independent runs
%   Tag        '' for main experiments, setting name for sensitivity runs
%   Params     parameter struct (LAMOC_DefaultParams, possibly modified)
%   Overwrite  (optional) true to discard existing results of this job
%
% Every (job, run) pair is one task. Tasks are executed with parfeval in
% the order of Jobs, so the most important jobs should come first. Each
% finished run is saved at once in Results_v2/_parts/...; after all runs
% of a job exist they are assembled into the usual result file
% (same format as before: ResultsGroup and Meta) and the parts are
% deleted. If the batch is interrupted, finished runs are kept and only
% the missing runs are executed next time.

    root = LAMOC_Root();
    nJ = numel(Jobs);
    SavePaths = cell(nJ, 1);

    % ---------------- Resolve jobs ----------------
    keep = false(nJ, 1);
    V = cell(nJ, 1);
    partDirs = cell(nJ, 1);

    for j = 1:nJ
        if ~isfield(Jobs, 'Overwrite') || isempty(Jobs(j).Overwrite)
            Jobs(j).Overwrite = false;
        end

        V{j} = LAMOC_VariantFlags(Jobs(j).Variant);

        % Variant-specific repair settings (REP_NOGO, TOPO_REP)
        ov = fieldnames(V{j}.RepairOverride);
        for q = 1:numel(ov)
            Jobs(j).Params.Repair.(ov{q}) = V{j}.RepairOverride.(ov{q});
        end
        SavePaths{j} = LAMOC_ResultFile(Jobs(j).Dataset, Jobs(j).Variant, Jobs(j).Tag, ...
            Jobs(j).Runs, Jobs(j).Params);
        [~, base] = fileparts(SavePaths{j});
        partDirs{j} = fullfile(root, 'Results_v2', '_parts', base);

        if Jobs(j).Overwrite
            if exist(SavePaths{j}, 'file'), delete(SavePaths{j}); end
            if exist(partDirs{j}, 'dir'), rmdir(partDirs{j}, 's'); end
        end

        keep(j) = ~exist(SavePaths{j}, 'file');
        if ~keep(j)
            fprintf('Done already, skipping: %s\n', SavePaths{j});
        end
    end

    todo = find(keep);
    if isempty(todo)
        return;
    end

    % ---------------- Data, loaded once per (dataset, GO aspect) ----------------
    dataKeys = {};
    DataList = {};
    dataIdx = zeros(nJ, 1);

    for j = todo'
        key = [Jobs(j).Dataset '|' V{j}.GOAspect];
        pos = find(strcmp(dataKeys, key), 1);
        if isempty(pos)
            fprintf('Loading data: %s\n', key);
            DataList{end+1} = LAMOC_PrepareData(Jobs(j).Dataset, V{j}.GOAspect); %#ok<AGROW>
            dataKeys{end+1} = key; %#ok<AGROW>
            pos = numel(DataList);
        end
        dataIdx(j) = pos;
    end

    % ---------------- Tasks ----------------
    taskJob = [];
    taskRun = [];
    for j = todo'
        for r = 1:Jobs(j).Runs
            if ~exist(PartFile(partDirs{j}, r), 'file')
                taskJob(end+1, 1) = j; %#ok<AGROW>
                taskRun(end+1, 1) = r; %#ok<AGROW>
            end
        end
    end

    T = numel(taskJob);
    fprintf('\nBatch: %d jobs, %d runs to execute\n', numel(todo), T);

    if T > 0

        pool = gcp('nocreate');
        if isempty(pool)
            pool = parpool('local', min(44, feature('numcores')));
        end
        fprintf('Workers: %d\n', pool.NumWorkers);

        DataConst = parallel.pool.Constant(DataList);

        F(1:T) = parallel.FevalFuture;
        for t = 1:T
            j = taskJob(t);
            F(t) = parfeval(pool, @LAMOC_RunTask, 1, DataConst, dataIdx(j), V{j}, ...
                Jobs(j).Params, taskRun(t), PartFile(partDirs{j}, taskRun(t)));
        end

        tBatch = tic;
        nOK = 0;
        nFail = 0;

        for k = 1:T
            try
                [t, sec] = fetchNext(F);
                nOK = nOK + 1;
                j = taskJob(t);
                elapsed = toc(tBatch) / 3600;
                fprintf('[%s] %4d/%d  %-11s %-10s %-34s run %2d  %6.1f min | elapsed %.2f h | est. left %.2f h\n', ...
                    datestr(now, 'HH:MM'), k, T, Jobs(j).Dataset, Jobs(j).Variant, Jobs(j).Tag, ...
                    taskRun(t), sec / 60, elapsed, elapsed / k * (T - k));
            catch err
                nFail = nFail + 1;
                fprintf('[%s] TASK FAILED: %s\n', datestr(now, 'HH:MM'), err.message);
            end
        end

        fprintf('Batch finished: %d runs OK, %d failed, %.2f h\n', nOK, nFail, toc(tBatch) / 3600);
    end

    % ---------------- Assemble result files ----------------
    for j = todo'
        AssembleJob(Jobs(j), V{j}, DataList{dataIdx(j)}, partDirs{j}, SavePaths{j});
    end
end


function f = PartFile(partDir, r)
    f = fullfile(partDir, sprintf('run_%03d.mat', r));
end


function AssembleJob(Job, V, Data, partDir, SavePath)

    MaxRun = Job.Runs;
    files = arrayfun(@(r) PartFile(partDir, r), (1:MaxRun)', 'UniformOutput', false);
    have = cellfun(@(f) exist(f, 'file') == 2, files);

    if ~all(have)
        fprintf('NOT complete (%d/%d runs): %s %s %s, will continue next time.\n', ...
            sum(have), MaxRun, Job.Dataset, Job.Variant, Job.Tag);
        return;
    end

    ResultsGroup = repmat(struct('Results', []), MaxRun, 1);
    RunTimeSeconds = zeros(MaxRun, 1);
    for r = 1:MaxRun
        S = load(files{r}, 'Res');
        ResultsGroup(r).Results = S.Res;
        RunTimeSeconds(r) = S.Res.Meta.RunTimeSeconds;
    end

    Params = Job.Params;

    rng(Params.InitSeedBase + 1, 'twister');
    Pop1 = CreatePopulationOverlapping(Data.ProteinLabelPairs, Params.PopSize);

    Footprint.A_ppi_MB = VarMB(Data.A_ppi);
    Footprint.A_go_MB = VarMB(Data.A_go);
    Footprint.InitialPopulation_MB = VarMB(Pop1);
    Footprint.ChromosomeLength = size(Data.ProteinLabelPairs, 1);

    Meta.LAMOCVersion = LAMOC_Version();
    Meta.MATLABVersion = version;
    Meta.Timestamp = datestr(now, 'yyyy-mm-dd HH:MM:SS');
    Meta.Dataset = Data.Dataset;
    Meta.Variant = V;
    Meta.Tag = Job.Tag;
    Meta.Params = Params;
    Meta.MaxRun = MaxRun;
    Meta.InitSeeds = Params.InitSeedBase + (1:MaxRun)';
    Meta.RunSeeds = Params.RunSeedBase + (1:MaxRun)';
    Meta.GOFile = Data.GOFile;
    Meta.GOMeta = Data.GOMeta;
    Meta.RunTimeSeconds = RunTimeSeconds;
    Meta.Footprint = Footprint;
    Meta.NumCores = feature('numcores');

    SaveDir = fileparts(SavePath);
    if ~exist(SaveDir, 'dir')
        mkdir(SaveDir);
    end

    save(SavePath, 'ResultsGroup', 'Meta', '-v7.3');
    rmdir(partDir, 's');

    fprintf('Saved: %s (mean run time %.1f min)\n', SavePath, mean(RunTimeSeconds) / 60);
end


function mb = VarMB(x) %#ok<INUSD>
    w = whos('x');
    mb = w.bytes / 2^20;
end

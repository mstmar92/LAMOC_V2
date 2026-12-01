function seconds = LAMOC_RunTask(DataConst, dataIdx, V, Params, r, partFile)
% LAMOC_RunTask
% Worker-side task of LAMOC_RunBatch: one run, saved immediately to its
% own checkpoint file so that finished runs survive an interruption.

    Data = DataConst.Value{dataIdx};

    Res = LAMOC_RunOne(Data, V, Params, r);

    partDir = fileparts(partFile);
    if ~exist(partDir, 'dir')
        mkdir(partDir);
    end

    tmp = [partFile '.tmp.mat'];
    save(tmp, 'Res', '-v7.3');
    movefile(tmp, partFile, 'f');   % a part file is either complete or absent

    seconds = Res.Meta.RunTimeSeconds;
end

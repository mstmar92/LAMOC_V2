function Res = LAMOC_RunOne(Data, V, Params, r)
% LAMOC_RunOne
% One independent LAMOC run (run number r).
% Run r always uses the same seeds (Params.InitSeedBase + r for the
% initial population, Params.RunSeedBase + r for the search), so the
% result does not depend on which worker or in which order it runs.

    tRun = tic;

    rng(Params.InitSeedBase + r, 'twister');
    Pop = CreatePopulationOverlapping(Data.ProteinLabelPairs, Params.PopSize);

    rng(Params.RunSeedBase + r, 'twister');

    Pop = Individual2CmplxDecodingOverlapping(Data.ProteinLabelPairs, Pop, Params.PopSize);

    Pop = ComputeFitnessOverlapping( ...
        Data.A_ppi, Data.A_go, Data.N, ...
        Data.IndicesInteractionProtein, Data.NumInteractionProtein, Data.MaxNumInteractionProtein, ...
        Pop, Params.PopSize);

    Res = LAMOC_MOEAD( ...
        Data.A_ppi, Data.A_go, Data.N, ...
        Data.IndicesInteractionProtein, Data.NumInteractionProtein, Data.MaxNumInteractionProtein, ...
        Pop, Params.PopSize, Data.ProteinLabelPairs, ...
        V.UseGOinFitness, V.UseMutation, V.UseRepair, ...
        Params);

    Res.Meta.Run = r;
    Res.Meta.InitSeed = Params.InitSeedBase + r;
    Res.Meta.RunSeed = Params.RunSeedBase + r;
    Res.Meta.RunTimeSeconds = toc(tRun);
    Res.Meta.MemUsedMB = MemUsedMB();   % memory in use at the end of the run (Windows only)
end


function mb = MemUsedMB()
    try
        m = memory;
        mb = m.MemUsedMATLAB / 2^20;
    catch
        mb = NaN;
    end
end

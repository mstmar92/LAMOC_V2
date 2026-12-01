function Params = LAMOC_DefaultParams()
% LAMOC_DefaultParams
% All LAMOC parameters in one place. The values are identical to those
% hard-coded in the original LAMOC implementation, so
% the algorithm itself is unchanged.
%
% Note: the recombination operator (Crossover.m) copies each gene from
% the first parent with probability 0.8 and from the second parent
% otherwise. This value is fixed inside Crossover.m and is reported here
% only for documentation.

    % ---------------- Evolutionary search ----------------
    Params.PopSize     = 100;
    Params.Generations = 100;
    Params.Neighbour   = 5;      % MOEA/D neighbourhood size T
    Params.Pm          = 0.2;    % per-protein mutation probability
    Params.CrossoverGeneBias = 0.8;   % documentation only (see Crossover.m)

    % ---------------- Mutation (Mutation_CTGM_Overlapping.m) ----------------
    Params.Mut.MinSize               = 3;
    Params.Mut.pAddTriangle          = 0.6;
    Params.Mut.pPrune                = 0.4;
    Params.Mut.MaxComplexAddsPerNode = 2;
    Params.Mut.MaxMovesPerNode       = 1;
    Params.Mut.GOScoreWeight         = 1.0;
    Params.Mut.GOAddThreshold        = 0.15;
    Params.Mut.GOPruneThreshold      = 0.10;

    % ---------------- Core-boundary repair (CoreBoundaryRepair.m) ----------------
    Params.Repair.MinSize              = 3;
    Params.Repair.CoreThreshold        = 0.60;
    Params.Repair.RemoveThreshold      = 0.25;
    Params.Repair.AlphaTopo            = 0.50;
    Params.Repair.BetaTri              = 0.30;
    Params.Repair.GammaGO              = 0.20;
    Params.Repair.AddThreshold         = 0.45;
    Params.Repair.GOAddThreshold       = 0.10;
    Params.Repair.MinInternalNeighbors = 2;
    Params.Repair.MaxBoundaryAdds      = 5;
    Params.Repair.MaxCandidatePool     = 20;

    % ---------------- Random seeds ----------------
    % Run r uses InitSeedBase + r for the initial population and
    % RunSeedBase + r for the evolutionary search (same as before).
    Params.InitSeedBase = 1000;
    Params.RunSeedBase  = 100000;
end

function V = LAMOC_VariantFlags(variant)
% LAMOC_VariantFlags
% Configurations used in the paper. The name used in the manuscript is
% given in brackets.
%
%   REP        GO objective + core-boundary repair            [LAMOC]
%   TOPO       conductance only, no GO, no repair             [TOPO]
%   TOPO_REP   conductance only + topology-only repair        [TOPO-R]
%   PPI_GO     conductance + GO objective, no repair          [PPI-GO]
%   MUT        PPI_GO + mutation of the earlier version       [PPI-GO-M]
%   REP_NOGO   REP, but the repair ignores GO (gamma = 0,
%              no GO condition, topology weights rescaled)     [LAMOC-TR]
%   REP_NOCC   REP with a GO layer built from BP and MF only  [LAMOC-noCC]
%   FULL       REP + mutation of the earlier version          [LAMOC+M]
%   FULL_NOCC  FULL with the BP + MF GO layer (not reported)

    V.Name = variant;
    V.RepairOverride = struct();   % fields copied into Params.Repair

    switch variant
        case 'TOPO'
            V.UseGOinFitness = false; V.UseMutation = false; V.UseRepair = false; V.GOAspect = '';
        case 'PPI_GO'
            V.UseGOinFitness = true;  V.UseMutation = false; V.UseRepair = false; V.GOAspect = 'ALL';
        case 'MUT'
            V.UseGOinFitness = true;  V.UseMutation = true;  V.UseRepair = false; V.GOAspect = 'ALL';
        case 'REP'
            V.UseGOinFitness = true;  V.UseMutation = false; V.UseRepair = true;  V.GOAspect = 'ALL';
        case 'FULL'
            V.UseGOinFitness = true;  V.UseMutation = true;  V.UseRepair = true;  V.GOAspect = 'ALL';
        case 'FULL_NOCC'
            V.UseGOinFitness = true;  V.UseMutation = true;  V.UseRepair = true;  V.GOAspect = 'BPMF';
        case 'REP_NOCC'
            V.UseGOinFitness = true;  V.UseMutation = false; V.UseRepair = true;  V.GOAspect = 'BPMF';
        case 'REP_NOGO'
            V.UseGOinFitness = true;  V.UseMutation = false; V.UseRepair = true;  V.GOAspect = 'ALL';
            V.RepairOverride = TopologyOnlyRepair();
        case 'TOPO_REP'
            V.UseGOinFitness = false; V.UseMutation = false; V.UseRepair = true;  V.GOAspect = '';
            V.RepairOverride = TopologyOnlyRepair();
        otherwise
            error('Unknown variant: %s', variant);
    end
end


function R = TopologyOnlyRepair()
% Repair without GO: the GO term is removed from the membership score and
% from the add gate, and the two topological weights (0.50, 0.30) are
% rescaled to sum to 1 so the thresholds keep the same meaning.
    R.GammaGO = 0;
    R.GOAddThreshold = 0;
    R.AlphaTopo = 0.50 / 0.80;
    R.BetaTri = 0.30 / 0.80;
end

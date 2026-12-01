# LAMOC

**A Layer-Aware Multi-Objective Evolutionary Framework for Detecting Overlapping Protein Complexes Using PPI and GO Semantic Layers**

Mustafa N. Abbas, David Broneske, Gunter Saake
Otto-von-Guericke-University Magdeburg

This repository contains the MATLAB implementation of LAMOC, the scripts that build the GO similarity layers, run all experiments and compute every result reported in the manuscript, and the summary results of all runs.

> **Version note.** This is version 2.0, which accompanies the revised manuscript. The code of the originally submitted version is kept in the release `v1.0-initial-submission`. In version 2.0, the decoded complexes are refined by the core-boundary repair without rewriting the edge-based chromosome (Baldwinian refinement), the mutation operator of the earlier version is no longer part of the framework, and all GO layers are rebuilt with one annotation pipeline.

## Overview

LAMOC represents a protein network as two layers over the same proteins:

* a **PPI layer** with the measured interactions, and
* a **GO layer** with the Wang semantic similarity of the proteins (BMA aggregation).

It minimizes two objectives with MOEA/D and an edge-based (locus) representation of overlapping complexes:

1. the average **conductance** of the complexes in the PPI layer, and
2. the average **GO coherence loss** of the complexes in the GO layer.

Every decoded offspring is refined by a **core-boundary repair** that removes weakly supported proteins and adds strongly supported neighbors, using connectivity, local cohesion and GO similarity.

## Requirements

* MATLAB R2021a or later (uses `matchpairs`, `parfeval`, `string` arrays)
* Parallel Computing Toolbox (optional, for running several runs in parallel)
* Python 3 with `pandas`, `numpy`, `scipy` (only for `analysis/statistics.py`)

## Quick example: Yeast-D1

The data needed to run LAMOC on the Yeast-D1 network are included in this repository:

```
DataSets/Protein/1-Protein-Yeast-D1-Files.mat   PPI network (990 proteins, 4,687 interactions)
DataSets/Complex/Complex-D1-Files.mat           reference complexes
DataSets/GO_v2/GO_Wang_Yeast-D1_ALL.mat         GO layer (Wang similarity, BMA)
```

Run in MATLAB from the repository root:

```matlab
Run_Example_YeastD1
```

The script runs LAMOC once on Yeast-D1, evaluates the result with both protocols and prints precision, recall and F-score next to the values reported in the paper. One run takes about 40 to 70 minutes on one core. Set `NumRuns = 10` in the script to repeat the setting of the paper.

## Data for the other networks

The other networks, the GO annotation files and the benchmark complexes are not included. To reproduce all results, place them in the following folders:

```
DataSets/Protein/   Gavin_FMvPCI_Files.mat, Collins_FMvPCI_Files.mat, Krogan_FMvPCI_Files.mat,
                    DIP-Hsapi_FMvPCI_Files_symbols.mat, 2-Protein-Yeast-D2-Files.mat,
                    4-Collins.mat, 5-Collins.mat
DataSets/Complex/   Complex-D2-Files.mat, 4-CYC2008.mat, 5-MIPS.mat
DataSets/GO/        sgd.gaf, goa_human.gaf, go-basic.obo
Benchmarks/         CYC2008_complexes.txt, CORUM_latest_full_human_size3.txt
```

| Data | Source | Version used in the paper |
|---|---|---|
| Gavin, Collins, Krogan, DIP-Hsapi | versions used by FMvPCI (Yang et al., 2025) | |
| Yeast-D1, Yeast-D2 | Zaki et al. (2012) | |
| CYC2008 | http://wodaklab.org/cyc2008/ | |
| CORUM (human) | https://mips.helmholtz-muenchen.de/corum/ | 5,628 human complexes |
| GO annotations | https://current.geneontology.org/products/pages/downloads.html | sgd.gaf 2026-01-27, goa_human.gaf 2026-03-28 |
| GO ontology | go-basic.obo | release 2026-03-25 |

## Reproducing the results

Run the scripts from the repository root in MATLAB:

```matlab
Build_All_GO_Layers          % builds DataSets/GO_v2/*.mat (all GO layers)
Run_Smoke_Test               % short check of the whole pipeline
Run_All_Experiments          % first experiment set (includes REP, TOPO, PPI_GO, MUT, FULL)
Run_Revision2_Experiments    % TOPO_REP, REP_NOGO, REP_NOCC, repair sensitivity, matched datasets
Evaluate_All                 % writes Results_v2/Summary/AllRuns.csv and Summary.csv
Analyze_Revision_Extras      % size distribution, CC validation, case studies
```

Then compute the statistics:

```bash
python analysis/statistics.py
```

Each finished run is saved immediately, so the experiment scripts can be stopped and restarted.

To run LAMOC alone on one network:

```matlab
LAMOC_RunExperiment('Collins', 'REP', 30)    % 30 runs of LAMOC on Collins
```

## Configuration names

The names in the code and in the manuscript differ as follows.

| Code | Manuscript | Description |
|---|---|---|
| `REP` | LAMOC | GO objective + core-boundary repair |
| `TOPO` | TOPO | conductance only, no repair |
| `TOPO_REP` | TOPO-R | conductance only + topology-only repair |
| `PPI_GO` | PPI-GO | conductance + GO objective, no repair |
| `MUT` | PPI-GO-M | PPI-GO + mutation of the earlier version |
| `REP_NOGO` | LAMOC-TR | LAMOC, repair without GO |
| `REP_NOCC` | LAMOC-noCC | LAMOC with a GO layer from BP and MF only |
| `FULL` | LAMOC+M | LAMOC + mutation of the earlier version |

All parameters are set in `LAMOC_DefaultParams.m`.

## Evaluation protocols

`LAMOC_Evaluate.m` implements the two protocols of the manuscript:

* `fair`: the reported solution is selected from the Pareto front without reference complexes (minimum distance to the ideal point); overlap score OS >= 0.2; predicted complexes with fewer than three proteins removed; exact maximum matching ratio.
* `legacy_bestF1`: the procedure of the published evolutionary methods (predicted complexes restricted to reference proteins, Jaccard >= 0.2, best F-score of the archive). `legacy_idealsel` applies the same matching to the reference-free selection.

## Repository content

| Path | Content |
|---|---|
| `*.m` | implementation, experiment and evaluation scripts |
| `DataSets/` | data of the Yeast-D1 example |
| `tests/` | equivalence test of the GO pipeline against the earlier implementation |
| `results/summary/` | `AllRuns.csv` (every run, every protocol) and `Summary.csv` (means and standard deviations) |
| `results/extras/` | size distribution, recall by complex size, CC validation and case studies |
| `analysis/statistics.py` | all statistical tests reported in the manuscript |

## Citation

If you use this code, please cite the LAMOC article (citation will be added after publication) and

> Abbas, M. N., Broneske, D., Saake, G. TOMOC: a topology-driven multi-objective evolutionary framework for robust overlapping protein complex detection in noisy PPI networks. *BMC Bioinformatics* (2026).

## License

This project is released under the MIT License (see `LICENSE`).

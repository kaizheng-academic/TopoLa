# IRIS+TopoLa

## Overview

For Figure 5, we clustered spots using the proportions of 44 cell types estimated by [IRIS](https://github.com/YingMa0107/IRIS). TopoLa updates the assignments and centers in the Hartigan–Wong algorithm. A paired merge and split preserves the number of regions. The method uses topological support to select a partition from each group of five initializations.

## Installation

Follow the [spatial installation instructions](../../REPRODUCE.md#installation-for-the-spatial-experiments). The first run compiles the modified Hartigan–Wong routine. See the [build script](../../src/spatial/build_iter.py) and the [R 4.5.3 source and license](../../src/spatial/vendor/).

## Datasets

The [DLPFC inputs](../../src/spatial/inputs/) include cell type proportions, coordinates, initial centers and the stored neighbor order for each of 12 sections.

## How to use `demo.py`

Run the first group for section 151672 from this directory.

```sh
python3 demo.py --slice 151672 --first-group
```

Omit both options to run all 40 groups per section. The script saves scores and assignments in `src/spatial/runs/` under the repository root. For the first group on section 151672, ARI increased from 0.4490 to 0.7513. See the [group scores](../../results/IRIS_groups.csv) for all sections.

## Export the IRIS profiles

Extract the [donor files](data/) into `data/` and run the following command from this directory.

```sh
Rscript export_profiles.R
```

The script exports the cell type proportions and initial centers to `runs/`. The [R example](demo.R) illustrates the earlier preprocessing procedure.

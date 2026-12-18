# IRIS and TopoLa

The [DLPFC inputs](../src/spatial/inputs/) contain a matrix of 44 cell-type proportions per slice, coordinates, initial centers and the stored nearest-neighbor ordering. The current implementation updates the Hartigan–Wong assignments and centers and evaluates a joint merge and split at fixed K. It selects among five starts using topological support. [Group scores](../results/IRIS_groups.csv) record the selected baseline and enhanced results.

With R, mclust, gfortran and [the Python requirements](../requirements.txt) installed, run from the repository root

```sh
python3 spatially_informed_clustering_with_the_integration_of_scRNA-seq_and_ST/demo.py --slice 151672 --first-group
```

The first group on 151672 gives ARI 0.4490 → 0.7513. Omit both flags to evaluate 40 groups on each of 12 sections. Outputs go to `src/spatial/runs/`. The first run compiles a local adaptation of the R 4.5.3 Hartigan–Wong routine. See [source and license](../src/spatial/vendor/) and the [build script](../src/spatial/build_iter.py). Set `FC` to the compiler path if needed.

The inputs start from [IRIS](https://github.com/YingMa0107/IRIS) composition estimates. The [original archive](https://drive.google.com/file/d/1I4LIoFcd1kSP4SGpsNAMPumnROuz9N6A/view?usp=share_link) contains donor-specific MatrixCombined files. Place the files under `Data/` and run `Rscript export_profiles.R` from this directory to export the original composition matrices and centers. The legacy `demo.R` illustrates the earlier preprocessing approach.

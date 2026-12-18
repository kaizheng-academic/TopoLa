# DLPFC inputs and clustering

[Run GraphST](../../Spatially_informed_clustering_of_ST/mclust/) or [run IRIS](../../spatially_informed_clustering_with_the_integration_of_scRNA-seq_and_ST/). The methods run independently.

The per-section NPZ files contain the 20-column GraphST representation `g`, centroids for the initial IRIS fit `C`, min–max scaled 44-column IRIS compositions `i`, the corresponding XY coordinates and the reference domain count `K`. Row indices are local to each method. The 50-neighbor indices `gnn` and the 10-neighbor arrays `inn_*` preserve tie ordering. `rep_42_*` and `rep_43_*` hold the additional GraphST representations. The stored graph normalization constant `rho` is the largest eigenvalue of the row-normalized neighborhood matrix multiplied by its transpose. The IRIS kernel is computed on first use.

The checks directory contains aligned integer reference codes. Negative codes are excluded from scoring. Inference uses the feature matrices, graph information and supplied number of regions. The evaluation step compares the selected assignments with these codes. The output filenames include the first seed of each five-start group.

`vendor/kmns.f` and `vendor/COPYING` are the R 4.5.3 source and license for the Hartigan–Wong routine. `build_iter.py` applies the transfer changes and builds a local shared library. The derived Fortran routine follows the same license.

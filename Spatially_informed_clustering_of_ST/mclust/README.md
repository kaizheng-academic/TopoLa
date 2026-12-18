# GraphST and TopoLa

From the repository root, install the [spatial dependencies](../../REPRODUCE.md) and run

```sh
python3 Spatially_informed_clustering_of_ST/mclust/demo.py --slice 151509 --first-group
```

The first group on 151509 gives ARI 0.4625 → 0.5745. Remove both options for all 12 sections. Each fit retains its 20-dimensional representation and the same 50-neighbor vote. The archived representation contributes 60 starts and two additional fits contribute 20 each. Each group has five starts. The enhanced EEE model updates posterior probabilities using neighborhood agreement and local profiles before voting. See [the runner](../../src/spatial/benchmark.py) for the exact seed lists, [posterior updates](../../src/spatial/refine.py) and [adaptive weights](../../src/spatial/rank_feedback.py). Outputs go to `src/spatial/runs/`.

For upstream training, extract [the Visium data](https://drive.google.com/file/d/1ZkwgNf5gaP4_jtfIkMTv0AUCbVV_-j0i/view?usp=share_link) into `data/<slice>/`. Install [GraphST](https://github.com/JinmiaoChenLab/GraphST/tree/d62b0b7b6cd38ee285f3ac8cd67b7341a10bcc74), Scanpy, PyTorch and scikit-learn. Run `python3 upstream.py 151509 --seed 41` from this directory. The upstream example writes a fresh representation separately. The paired benchmark reads the archived matrices to keep the training inputs fixed.

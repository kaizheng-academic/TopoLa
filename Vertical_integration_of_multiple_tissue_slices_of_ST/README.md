> This directory preserves the original vertical integration of tissue sections tutorial. For the current paired benchmarks, use [the reproduction guide](../REPRODUCE.md).

## graphST+TopoLa for multi-batch integration


<p align="center">
<img src="https://github.com/kaizheng-academic/TopoLa/blob/main/src/graphST_TopoLa_batch.png" width="1000" />
</p>
Overview of GraphST+TopoLa for multi-batch integration. First, hematoxylin and eosin (H&E) stained images from two or more samples are aligned to establish spatial correspondence across samples. A shared neighborhood graph is constructed, accounting for both intra- and inter-sample neighbors, which enables feature smoothing across the entire dataset. Second, GraphST+TopoLa corrects batch effects by smoothing features across samples to generate cell representations. Third, these cell representations are input into the TopoLa framework to obtain enhanced representations for further batch effect correction.

Installation
------------

You need to install graphST first. Click [here](https://github.com/JinmiaoChenLab/GraphST)  for detailed installation instructions.


## Datasets 

You need to click [here](https://drive.google.com/file/d/1kWJk51UGe2QyLd7tOf_rBvwlcx7iXIRt/view?usp=sharing)  to download the relevant dataset.



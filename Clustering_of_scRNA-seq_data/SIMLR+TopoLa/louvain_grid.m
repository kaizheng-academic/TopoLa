function cfg=louvain_grid()
% Absolute penalties (not reciprocal, rank fractions or multiples).
cfg.exponents=-9:9;
cfg.lambdas=10.^cfg.exponents;
cfg.resolutions=1;
cfg.seeds=0:4;
cfg.tolerance=1e-12;
end

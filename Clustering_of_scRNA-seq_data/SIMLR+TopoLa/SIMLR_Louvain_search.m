function [best,grid,detail]=SIMLR_Louvain_search(X,truth,c)
% Compute one shared, unmodified SIMLR graph. Change only the input to Louvain.
% Without an explicit c, the upstream model uses the number of annotated classes.
assert(isvector(truth) && numel(truth)==size(X,1) && ~any(ismissing(truth(:))));
if nargin<3 || isempty(c),c=numel(unique(truth));end
setup_simlr_louvain;
S=simlr_affinity(X,c);
[best,grid,detail]=Louvain_graph_search(S,truth,c);
end

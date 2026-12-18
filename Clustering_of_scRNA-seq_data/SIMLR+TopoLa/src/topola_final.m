function [S,stats]=topola_final(A,values,writer)
% Apply TopoConv exactly once to the frozen, accepted SIMLR graph.
% Each lambda uses the same unfiltered A, never the output of another lambda.
if nargin<3,writer=[];end
validateattributes(A,{'double','single'},{'real','finite','nonempty','2d','square'});
validateattributes(values,{'numeric'},{'vector','real','positive','finite','nonempty'});
assert(isequal(A,A'),'SIMLR:Symmetry','SIMLR graph must be symmetric.');
[U,T,V]=svd(full(A),'econ');
sv=diag(T);S=[];stats=[];
if isempty(writer),assert(isscalar(values),'A vector of lambdas requires a writer.');end
for j=1:numel(values)
    tau=values(j);
    d=sv.^3./(sv.^2+tau);
    Y=(U.*d')*V';
    Z=(Y+Y')/2;
    assert(all(isfinite(Z(:))));
    rec=struct('lambda_topola',tau,'rank_input',numel(sv),'relative_change', ...
          norm(Z-A,'fro')/max(norm(A,'fro'),eps),'skew',norm(Y-Y','fro')/max(norm(Y,'fro'),eps));
    if isempty(writer),S=Z;stats=rec;else,writer(j,Z,rec);end
end
end

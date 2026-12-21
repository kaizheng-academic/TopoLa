function [S,stats]=topola_final(A,tau)
% Apply TopoConv once to the final SIMLR affinity.
validateattributes(A,{'double','single'},{'real','finite','nonempty','2d','square'});
validateattributes(tau,{'numeric'},{'real','positive','finite','scalar'});
assert(isequal(A,A'),'SIMLR:Symmetry','SIMLR graph must be symmetric.');
[U,T,V]=svd(full(A),'econ');
sv=diag(T);
d=sv.^3./(sv.^2+tau);
Y=(U.*d')*V';
S=(Y+Y')/2;
assert(all(isfinite(S(:))));
stats=struct('lambda_topola',tau,'rank_input',numel(sv),'relative_change', ...
    norm(S-A,'fro')/max(norm(A,'fro'),eps),'skew',norm(Y-Y','fro')/max(norm(Y,'fro'),eps));
end

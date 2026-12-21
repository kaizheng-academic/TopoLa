function [y,S,Q,info]=SIMLR_Louvain_lambda(X,c,lambda,gamma,seeds)
% Replay one configuration with an absolute TopoLa penalty.
% lambda=[] selects SIMLR without TopoLa. Both methods use weighted Louvain.
% Reference cluster assignments are not inputs.
if nargin<4 || isempty(gamma),gamma=1;end
validateattributes(gamma,{'numeric'},{'scalar','real','finite'});
assert(gamma==1,'SIMLR:FixedGamma','Louvain resolution is fixed at gamma=1 for both branches.');
if nargin<5 || isempty(seeds),seeds=0:4;end
setup_simlr_louvain
[S,~,fit]=simlr_affinity(X,c);
if ~isempty(lambda)
    validateattributes(lambda,{'numeric'},{'scalar','finite','real','positive'});
    [S,post]=topola_final(S,lambda);
    fit.topola=true;fit.lambda_topola=post.lambda_topola;
    fit.site='final_before_louvain';
end
[y,Q,info]=simlr_partition(S,seeds,gamma);
info.fit=fit;
end

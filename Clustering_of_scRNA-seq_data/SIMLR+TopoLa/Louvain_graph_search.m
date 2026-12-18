function [best,grid,detail]=Louvain_graph_search(S,truth,c)
% Exhaustive, per-dataset supervised selection on Louvain outputs only.
% S is the final SIMLR affinity, already learned. c is optional metadata only.
% Both branches use gamma=1. Select only the TopoLa penalty by mean ARI.
% NMI is reported on the same five partitions.
% The results are retrospective, not an independent test.
setup_simlr_louvain;
cfg=louvain_grid;
assert(isvector(truth) && numel(truth)==size(S,1) && ~any(ismissing(truth(:))));
[~,~,reference]=unique(truth(:));n=size(S,1);
if nargin<3 || isempty(c),c=NaN;end
validateattributes(S,{'double','single'},{'square','real','finite','nonempty'});
assert(isequal(S,S'),'Expected an undirected similarity matrix.');
G=numel(cfg.resolutions); B=numel(cfg.seeds); H=numel(cfg.lambdas)+1;
aux=zeros(H*G,3);AR=zeros(H*G,B);NM=AR;Q=AR;counts=AR;
% Save integer partitions once so the selected labels need no further fits.
if n<=65535, Y=zeros(n,B,H*G,'uint16'); else,Y=zeros(n,B,H*G,'uint32');end
score_one(0,S,NaN);
topola_final(S,cfg.lambdas,@score_fit);
method=repmat("SIMLR+TopoLa",H*G,1);method(1:G)="SIMLR";
grid=table(method,aux(:,1),aux(:,2),aux(:,3),mean(AR,2),mean(NM,2),mean(counts,2), ...
    'VariableNames',{'method','lambda_id','lambda','gamma','ARI','NMI','mean_clusters'});
assert(G==1 && cfg.resolutions==1);
b=1;t=pick(2:H);
grid.selected=false(H*G,1);grid.selected([b t])=true;
best=grid([b t],:);
detail=struct('seeds',cfg.seeds,'ARI',AR,'NMI',NM,'Q',Q,'num_communities',counts, ...
    'c',c,'baseline_labels',Y(:,:,b),'enhanced_labels',Y(:,:,t));
    function score_fit(ix,A,meta)
        score_one(ix,A,meta.lambda_topola);
    end
    function score_one(ix,A,tau)
        for j=1:G
            slot=ix*G+j;resolution=cfg.resolutions(j);
            [lab,q,diagnostics]=simlr_partition(A,cfg.seeds,resolution);
            Y(:,:,slot)=lab;
            Q(slot,:)=q;counts(slot,:)=diagnostics.num_communities;
            aux(slot,1:3)=[ix tau resolution];
            for k0=1:B
                [AR(slot,k0),NM(slot,k0)]=score_pair(reference,lab(:,k0));
            end
        end
    end
    function h=pick(indices)
        val=grid.ARI(indices);ties=indices(val>=max(val)-cfg.tolerance);
        disp_order=[abs(grid.lambda_id(ties)-10),grid.lambda_id(ties)];
        [~,ord]=sortrows(disp_order,[1 2]);h=ties(ord(1));
    end
end

function [a,b]=score_pair(truth,pred)
% Contingency-table ARI and geometric-entropy NMI.
n=numel(truth); C=accumarray([truth,pred],1);
r=sum(C,2);s=sum(C,1)';
comb=@(x) sum(x(:).*(x(:)-1))/2;
rr=comb(r);ss=comb(s);ec=rr*ss/(n*(n-1)/2);
den=(rr+ss)/2-ec;
if den==0,a=1;else,a=(comb(C)-ec)/den;end
[i,j,z]=find(C);
I=sum((z/n).*log(n*z./(r(i).*s(j))));
entropy=@(v) -sum((v(v>0)/n).*log(v(v>0)/n));
normH=sqrt(entropy(r)*entropy(s));
if normH==0,b=double(nnz(r)==1 && nnz(s)==1);else,b=I/normH;end
end

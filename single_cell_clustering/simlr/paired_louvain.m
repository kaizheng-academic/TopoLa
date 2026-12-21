function detail = paired_louvain(X,truth,penalty)
% Both branches use the same final SIMLR affinity and node-order seeds.
assert(isvector(truth) && numel(truth)==size(X,1) && ~any(ismissing(truth(:))));
[~,~,reference]=unique(truth(:));
c=max(reference);
S=simlr_affinity(X,c);
seeds=0:4;
gamma=1;
[base,Q0,info0]=simlr_partition(S,seeds,gamma);
[enh,Q1,info1]=simlr_partition(topola_final(S,penalty),seeds,gamma);
AR=zeros(2,numel(seeds));
NM=AR;
for j=1:numel(seeds)
    [AR(1,j),NM(1,j)]=score_pair(reference,base(:,j));
    [AR(2,j),NM(2,j)]=score_pair(reference,enh(:,j));
end
detail=struct('seeds',seeds,'gamma',gamma,'lambda',penalty,'ARI',AR,'NMI',NM, ...
    'Q',[Q0(:)';Q1(:)'],'num_communities',[info0.num_communities(:)';info1.num_communities(:)'], ...
    'c',c,'baseline_labels',base,'enhanced_labels',enh);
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

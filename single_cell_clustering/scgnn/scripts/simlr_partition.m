function [labels,Q,info]=simlr_partition(W,seeds,gamma)
% Weighted undirected Louvain, one column per prespecified node-order seed.
% Blondel et al. (2008), doi:10.1088/1742-5468/2008/10/P10008
% The class labels and the requested number of clusters are not inputs.
if nargin<2 || isempty(seeds),seeds=0;end
if nargin<3 || isempty(gamma),gamma=1;end
validateattributes(W,{'numeric','logical'},{'real','finite','2d','square','nonempty'});
validateattributes(seeds,{'numeric'},{'real','vector','nonempty','integer','>=',0,'<=',2^32-1});
validateattributes(gamma,{'numeric'},{'real','finite','scalar','positive'});
n=size(W,1); W=double(W); W=(W+W')/2;
W(1:n+1:end)=0; info.min_before=min(W(:));
info.negative_mass=sum(abs(W(W<0)))/max(sum(abs(W(:))),eps);
% Input graphs are similarities on the SIMLR scale. Zero out roundoff.
W=max(W,0);
if issparse(W)
    [ii,jj,w]=find(W);keep=w>1e-12;
    W=sparse(ii(keep),jj(keep),w(keep),n,n);
else
    W(W<=1e-12)=0; W=sparse(W);
end
info.edges=nnz(W)/2; info.isolates=full(sum(sum(W,2)==0));
info.resolution=gamma; info.seeds=seeds(:)';
labels=zeros(n,numel(seeds));Q=nan(1,numel(seeds));
info.trace=cell(1,numel(seeds));
for r=1:numel(seeds)
    rs=RandStream('mt19937ar','Seed',seeds(r));
    [labels(:,r),Q(r),info.trace{r}]=optimize(W,gamma,rs);
end
info.num_communities=arrayfun(@(j) numel(unique(labels(:,j))),1:numel(seeds));
end

function [labels,Q,trace]=optimize(A,gamma,rs)
% W includes both directions of each edge. M is twice the edge weight.
% At higher levels diagonal entries are internal edge mass and must remain.
N=size(A,1);labels=(1:N)'; M=full(sum(A(:)));
if M==0
    Q=NaN;trace=[];return
end
d=full(sum(A,2));Q=full(sum(diag(A)))/M-gamma*sum((d/M).^2);
trace=Q;
while true
    n=size(A,1);
    degree=full(sum(A,2));
    community=(1:n)'; total=degree;
    [a,b,c]=find(A);
    keep=a~=b;
    edges=a(keep);weights=c(keep);
    ptr=[1;1+cumsum(accumarray(b(keep),1,[n,1]))];
    move=true;
    while move
        move=false;
        for i=randperm(rs,n)
            if ptr(i+1)==ptr(i),continue;end
            bins=ptr(i):(ptr(i+1)-1);
            nbr=community(edges(bins));
            incident=accumarray(nbr(:),weights(bins),[n 1],@sum,0);
            old=community(i);ki=degree(i);
            total(old)=total(old)-ki;
            % Constant terms, including internal self loops, cancel in a move.
            score=incident-(gamma*ki/M)*total;
            current=score(old);
            score(incident==0)=-Inf;
            [best,to]=max(score);
            if to~=old && best-current>1e-14*M
                community(i)=to;move=true;
            end
            total(community(i))=total(community(i))+ki;
        end
    end
    [~,~,compact]=unique(community);
    k=max(compact);
    if k==n, break; end
    P=sparse((1:n)',compact,1,n,k);
    pooled=P'*A*P;
    pooled=(pooled+pooled')/2;
    Qnext=full(sum(diag(pooled)))/M-gamma*sum((full(sum(pooled,2))/M).^2);
    assert(Qnext>=Q-1e-10,'Louvain:Modularity','Modularity decreased.');
    if Qnext<=Q, break; end
    labels=compact(labels); trace(end+1)=Qnext; %#ok<AGROW>
    improvement=Qnext-Q; Q=Qnext; A=pooled;
    if improvement<=1e-7 || k==1, break; end
end
end

function sweep(tag,branch,part,parts,seeds,only)
% Rebuild every candidate from the unmodified scGNN output. No truth file is read.
base=fileparts(fileparts(mfilename('fullpath')));
cd(base);addpath(fullfile(base,'code'));
if nargin<5, seeds=0:4; end
if nargin<6, only='';end
maxNumCompThreads(1);
p=readtable('inputs/verified.csv','TextType','string');
[~,order]=sort(p.cell_count,'descend');
if ~isempty(only),order=find(p.dataset==string(only));end
order=order(part:parts:end);
if seeds(1)>0
    pick=readtable(fullfile('results',[tag '_' branch '_0'],'frozen.csv'),'TextType','string');
    assert(height(pick)==height(p) && all(ismember(p.dataset,pick.dataset)))
end
cfg=louvain_grid;
folder=fullfile('results',[tag '_' branch '_' num2str(seeds(1))]);
if ~isfolder(folder),mkdir(folder);end
for dataset_id=order'
    name=char(p.dataset(dataset_id));src=fullfile('rebuild',tag,[name '.mat']);
    assert(isfile(src),'Missing scGNN graph %s',src);
    slots=0:19;
    if seeds(1)>0
        slots=[0 pick.slot(pick.dataset==string(name))];
    end
    mask=arrayfun(@(id) ~isfile(fullfile(folder,sprintf('%s_%02d.mat',name,id))),slots);
    slots=slots(mask);
    if isempty(slots),continue;end
    data=load(src);A=double(data.A);N=size(A,1);assert(N==p.cell_count(dataset_id))
    assert(isequal(double(data.rows(:)),(0:N-1)'))
    if ismember(string(branch),["wide","wideSym"])
        A=make_graph(data.Z,min(60,round(1.5*sqrt(N))));
    end
    switch branch
       case {'direct','wide'}
          [U,S,V]=svd(A,'econ');
       case {'symmetric','wideSym'}
          [U,S,V]=svd((A+A')/2,'econ');
       case 'embed'
          [U,S,V]=svd(data.Z,'econ');
       otherwise
          error('unknown branch');
    end
    d=diag(S);
    for id=slots
        tic;lambda=NaN;
        if id==0
            B=A;
        else
            lambda=cfg.lambdas(id);
            B=(U.*(d.^3./(d.^2+lambda))')*V';
            if strcmp(branch,'embed')
                B=make_graph(B);
            end
        end
        gamma=1;
        if exist('ml_move','file')==3
            [Y,Q,info]=fast_partition(B,seeds,gamma);
        else
            [Y,Q,info]=simlr_partition(B,seeds,gamma);
        end
        labels=uint16(Y);edges=info.edges;isolates=info.isolates;negative=info.negative_mass;
        assert(all(isfinite(Q))&&isequal(size(Y),[N,numel(seeds)]))
        target=fullfile(folder,sprintf('%s_%02d.mat',name,id));
        assert(~isfile(target))
        tmp=[target '.pending.mat'];
        save(tmp,'labels','Q','edges','isolates','negative','name','id','seeds','gamma','lambda','branch','-v6')
        movefile(tmp,target);
        fprintf('DONE %s %d %d %.2fs\n',name,id,edges,toc);
    end
end
fprintf('COMPLETE %s %d\n',branch,part)
end
function B=make_graph(Z,k)
  if nargin<2,k=10;end
  N=size(Z,1);[idx,D]=knnsearch(Z,Z,'K',k+1,'Distance','euclidean','NSMethod','exhaustive');
  D=D(:,2:end);idx=idx(:,2:end);
  ok=D<=(mean(D,2)+std(D,1,2));
  rr=repmat((1:N)',1,k);
  B=full(sparse(rr(ok),idx(ok),1,N,N));
end

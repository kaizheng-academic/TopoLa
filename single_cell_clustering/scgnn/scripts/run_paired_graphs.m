function run_paired_graphs()
% Compare the directed 10-neighbor graph with a single filtered graph.
maxNumCompThreads(1);
manifest=readtable('inputs/verified.csv','TextType','string');
settings=readtable('settings.csv','TextType','string');
folder=fullfile('results','quick_direct_5');
if ~isfolder(folder), mkdir(folder); end
seeds=5:9;
gamma=1;
assert(height(manifest)>0 && numel(unique(manifest.dataset))==height(manifest));
for k=1:height(manifest)
    name=char(manifest.dataset(k));
    lambda=settings.lambda(settings.dataset==string(name));
    validateattributes(lambda,{'numeric'},{'real','positive','finite','scalar'});
    data=load(fullfile('rebuild','quick',[name '.mat']),'A','rows');
    A=double(data.A);
    N=manifest.cell_count(k);
    assert(isequal(size(A),[N N]) && isequal(double(data.rows(:)),(0:N-1)'));
    [U,S,V]=svd(A,'econ');
    d=diag(S);
    for arm=["baseline","TopoLa"]
        if arm=="baseline"
            B=A;
        else
            B=(U.*(d.^3./(d.^2+lambda))')*V';
        end
        [Y,Q,info]=simlr_partition(B,seeds,gamma);
        assert(all(isfinite(Q)) && isequal(size(Y),[N,numel(seeds)]));
        labels=uint16(Y);
        edges=info.edges;
        isolates=info.isolates;
        method=char(arm);
        target=fullfile(folder,[name '_' method '.mat']);
        save(target,'labels','Q','edges','isolates','name','method','seeds','gamma','lambda','-v6');
    end
end
end

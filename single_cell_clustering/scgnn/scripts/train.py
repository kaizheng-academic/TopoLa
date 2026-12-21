"""Run Wang et al. scGNN through the last graph used in E1. No annotation loaded."""
import sys,os,random,subprocess,hashlib,json,time,traceback,contextlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd
from scipy.io import savemat
base=Path(__file__).resolve().parents[1];src=base/'upstream'
src=Path(os.environ.get('SCGNN_SOURCE',src)).resolve()
sys.path.insert(0,str(src))
def driver():
    s=(src/'scGNN.py').read_text()
    # Neither test labels nor the downstream imputation step participate in building the final graph.
    s=s[:s.index('    # Use new dataloader\n    print(',s.index('# Update\n        listResultOld'))]
    a="data, genelist, celllist = loadscExpression("
    s=s[:s.index(a)]+"""data = prepared.T
genelist = np.arange(data.shape[0])
celllist = np.arange(data.shape[1])
"""+s[s.index("print('---'",s.index(a)):]
    # Python captures the initial loader in the default argument of train(). Make the current
    # cluster/iteration loader explicit, and cut the previous epoch's autograd graph.
    s=s.replace('epoch,  EMFlag=True)','epoch, train_loader=train_loader, EMFlag=True)').replace('epoch, EMFlag=True)','epoch, train_loader=train_loader, EMFlag=True)')
    s=s.replace('reconUsage = recon[clusterIndex]','reconUsage = recon.detach()[clusterIndex]').replace('scDataInter = scDatasetInter(recon)','scDataInter = scDatasetInter(recon.detach())')
    assert s.count('epoch, train_loader=train_loader, EMFlag=True)')>=2
    s=s.replace('zOut = z.detach().cpu().numpy()','zOut = z.detach().cpu().numpy(); stages.append(zOut.copy())')
    return s
def run(args):
    tag,name,config=args;path=base/'rebuild'/tag;dest=path/(name+'.mat')
    if dest.exists():return name,'exists'
    tick=time.time()
    logfile=base/'logs'/f'{tag}_{name}.txt'
    with logfile.open('w') as fp, contextlib.redirect_stdout(fp),contextlib.redirect_stderr(fp):
        try:
            import igraph,torch
            from threadpoolctl import threadpool_limits
            torch.set_num_threads(1)
            igraph.set_random_number_generator(random.Random(1))
            np.random.seed(1);random.seed(1)
            dd=np.load(base/'inputs'/f'{name}.npz')
            X=dd['X'];rows=dd['rows'];nc=len(rows)
            assert np.array_equal(rows,np.arange(nc))
            sys.argv=[str(src/'scGNN.py'),'--datasetName',name,'--datasetDir','./','--outputDir',str(path)+'/', '--nonsparseMode','--no-cuda','--seed','1','--coresUsage','1',*config]
            print('Arguments:',sys.argv,flush=True)
            env={'__name__':'__main__','__file__':str(src/'scGNN.py'),'prepared':X,'stages':[]}
            with threadpool_limits(limits=1):exec(compile(driver(),str(src/'scGNN.py'),'exec'),env)
            e=np.asarray(env['edgeList'])
            i,j=e[:,:2].astype(int).T
            A=np.zeros((nc,nc),dtype=np.uint8)
            A[i,j]=e[:,2]
            assert len(e)==nc*10 and np.all(np.bincount(i,minlength=nc)==10)
            Z=env['zOut'].astype('float64')
            assert np.isfinite(Z).all() and Z.shape==(nc,128) and np.array_equal(Z,env['stages'][-1])
            assert env['scData'].features.shape==X.shape and np.array_equal(env['scData'].features,X)
            tmp=dest.with_suffix('.pending')
            savemat(tmp,dict(A=A,Z=Z,Zfirst=env['stages'][0],rows=rows,rounds=len(env['stages'])-1),appendmat=False)
            tmp.rename(dest)
            result=(name,'OK',nc,len(env['stages'])-1,int(A.sum()),len(np.unique(Z,axis=0)),round(time.time()-tick,2))
            print(result,flush=True)
            return result
        except Exception:
            traceback.print_exc()
            return name,'ERROR'
cfg=['--Regu-epochs','50','--EM-epochs','20','--cluster-epochs','20','--EM-iteration','2']
if __name__=='__main__':
    opts=sys.argv[1:];tag=opts[0]
    if tag!='quick': raise ValueError('This benchmark uses quick mode')
    rev=subprocess.check_output(['git','-C',str(src),'rev-parse','HEAD'],text=True).strip()
    if rev!='09ac50ba0a2bbf87535613a2d284872074804d02': raise ValueError('Check scGNN revision')
    plan=pd.read_csv(base/'inputs/verified.csv').sort_values('cell_count',ascending=False)
    out=base/'rebuild'/tag;out.mkdir(exist_ok=True)
    (out/'scGNN_graph_stage.py').write_text(driver())
    sel=opts[1:] or list(plan.dataset)
    setting=cfg if tag=='model' else json.loads((base/f'{tag}.json').read_text())
    with ProcessPoolExecutor(min(6,len(sel))) as ex:
        import concurrent.futures
        jobs=[ex.submit(run,(tag,n,setting)) for n in sel]
        for f in concurrent.futures.as_completed(jobs):
            result=f.result()
            print(result,flush=True)
            if result[1]=='ERROR': raise RuntimeError('See logs for '+result[0])

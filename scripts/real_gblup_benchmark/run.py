from pathlib import Path
import sys
import os
import numpy as np
import pandas as pd
import torch
from sklearn.model_selection import KFold
from gblup import predict_gblup

root = Path.cwd()
mode, index = sys.argv[1:]
index = int(index)
torch.set_num_threads(1)
out = root/'results'/mode
out.mkdir(parents=True, exist_ok=True)
if mode == 'within':
    os.chdir(root.parent/'within16w')
    from within16w import get_data
    job, fold = divmod(index,5)
    row = pd.read_csv(root/'within.csv').iloc[job]
    x,y,_ = get_data(row.panel,row.trait)
    ix = np.flatnonzero(np.isfinite(y))
    assert len(ix)==row.n
    a,b = list(KFold(5,shuffle=True,random_state=123).split(ix))[fold]
    a,b = ix[a],ix[b]
    old = pd.read_csv(Path('results')/row.panel/row.trait/str(fold)/'pred.csv')
    np.testing.assert_array_equal(old.row,b)
    np.testing.assert_allclose(old.measured,y[b])
    pred = predict_gblup(x[a],x[b],y[a])
    df = pd.DataFrame(dict(id=b,measured=y[b],Predictotype=old.WeightedM16,**pred))
else:
    import expand_fit as ex
    row = pd.read_csv(root/'transfers.csv').iloc[index]
    task = int(row.task)
    base = root.parent/'transfer_compare'
    os.chdir(base)
    if task < 234:
        plan = pd.read_csv(base/'cache/plan.csv').iloc[task]
        src,dst,trait,hold = plan[['source','target','trait','hold']]
        shared = Path('../within17/cache')
        if src=='RDP1':
            lab,_,x = ex.load(shared/src)
            group = pd.read_csv(base/'cache/groups.csv',dtype=str).set_index('sample').group.loc[lab.index]
            y = lab[trait].astype(float)
            a,b = group.ne(hold)&y.notna(),group.eq(hold)
            target,truth = x[b],y[b]
        elif src in ['Ames','Goodman']:
            lab,m,x = ex.load(shared/src)
            target_lab,tm,target = ex.load(shared/dst)
            assert m.equals(tm)
            y = lab[trait].astype(float)
            a,truth = y.notna(),target_lab[trait].astype(float)
        else:
            lab,_,x = ex.load(base/'cache'/('AT_'+trait))
            a,b = lab.role.eq('source_train'),lab.role.eq('target_test')
            if src=='AtPoly':
                a,b=b,a
            y = lab[trait].astype(float)
            a = a & y.notna()
            target,truth=x[b],y[b]
        assert sum(a)==plan.n_train and len(truth)==plan.n_predict
        assert not set(y[a].index)&set(truth.index)
        old = pd.read_csv(base/'results'/str(task)/'predictions.csv',dtype={'sample':str}).set_index('sample')
        old = old.loc[truth.index.astype(str),'M16'].to_numpy()
        train, response=x[a],y[a].to_numpy()
        ids=truth.index
    elif task < 237:
        import transfer17 as tr
        name='panel'+str(task-233)
        folder=Path('../night13/rebuilt')/name
        train_ids,markers,train,response,_,test=tr.getdata(folder)
        ids,cols,target=tr.matrix(test)
        assert markers==cols and not set(train_ids)&set(ids)
        archived = pd.read_csv(Path('../transfer16w/docs/results/transfer17')/(name+'.csv'),dtype={'sample':str}).set_index('sample')
        reference = pd.read_csv(root/'references'/(name+'.csv'),dtype={'sample':str}).set_index('sample')
        ids = list(map(str,ids))
        old = archived.loc[ids,'M16'].to_numpy()
        truth = reference.iloc[:,0].loc[ids].to_numpy()
        train, target, response = map(np.asarray,(train,target,response))
    else:
        h=Path('../within16w/human')
        gene=['COMT','BCR','CHEK2'][(task-237)//5]
        pops=pd.read_table(h/'samples',index_col=0)['pop'].loc[pd.read_csv(h/'geu.ids',header=None)[0]]
        parts={p:np.load(h/f'GEU_{p}_{gene}.npz') for p in sorted(pops.unique())}
        test=sorted(parts)[(task-237)%5]
        train=np.empty((sum(pops!=test),parts[test]['x'].shape[1]),np.float32)
        response=np.empty(len(train))
        for p,z in parts.items():
            assert np.array_equal(z['pos'],parts[test]['pos'])
            if p!=test:
                keep=pops[pops!=test].eq(p)
                train[keep],response[keep]=z['x'],z['y']
        target,truth=parts[test]['x'],parts[test]['y']
        ids=np.arange(len(truth))
        old=None
    pred=predict_gblup(train,target,np.asarray(response).ravel())
    df=pd.DataFrame(dict(id=ids,measured=np.asarray(truth),**pred))
    if old is not None:
        df['Predictotype']=old
    df=df.loc[np.isfinite(df.measured)]
    if old is not None:
        assert abs(df.Predictotype.corr(df.measured)-row.r)<1e-5
assert np.isfinite(df[['WeightedGBLUP','FixedSnpGBLUP']]).all().all()
df.to_csv(out/f'{index}.tmp',index=False)
(out/f'{index}.tmp').replace(out/f'{index}.csv')

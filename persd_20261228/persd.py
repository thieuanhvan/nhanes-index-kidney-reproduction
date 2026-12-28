import os,sys,json,csv,math,importlib.util
import numpy as np
H=os.path.dirname(os.path.abspath(__file__));T=os.path.join(os.path.dirname(H),'tools');X=os.path.join(os.path.dirname(H),'extraction')
sys.path.insert(0,T)
import m1_lib_i139 as lib
S={r['rec_id']:r for r in json.load(open(X+'/spec_table_i139.json',encoding='utf-8'))}
R=[r for r in csv.DictReader(open(X+'/m1_results_i139.tsv',encoding='utf-8'),delimiter='\t') if r['status']=='run']
k=int(sys.argv[1])
for r in R[k::4]:
    i=r['rec_id']
    try:
        sp=importlib.util.spec_from_file_location('b',f'{T}/m1_specs/{i}.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);b=m.build(lib)
        df,w=b['df'],b['weight']
        if w is None:df['_w1']=1.0;w='_w1'
        res=lib.svy_logit(df,b['y'],b['terms'],w,domain=b['domain']);t=res['table'].loc[b['target']]
        c=b['domain'].fillna(False).astype(bool)&df[[b['y']]+b['terms']].notna().all(axis=1)&(df[w].fillna(0)>0)
        x=df.loc[c,b['target']].astype(float).to_numpy();ww=df.loc[c,w].astype(float).to_numpy()
        mu=np.average(x,weights=ww)
        o=dict(rec_id=i,rank=r['rank'],pub=S[i]['estimate'],scale=S[i]['exposure_scale'],rep=float(t.OR),lo=float(t.lo),hi=float(t.hi),n=res['n'],n_pub=S[i]['n_analytic'],nuniq=len(np.unique(x)),sd_w=float(np.sqrt(np.average((x-mu)**2,weights=ww))),sd_u=float(x.std(ddof=1)))
    except Exception as e:o=dict(rec_id=i,error=repr(e))
    print(json.dumps(o),flush=True)

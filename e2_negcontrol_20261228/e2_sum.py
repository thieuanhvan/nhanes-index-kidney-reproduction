import json,glob,math,csv,collections
import numpy as np
D=collections.OrderedDict()
for f in sorted(glob.glob('e2_?.jsonl')):
    for l in open(f):
        d=json.loads(l);assert 'error' not in d,d;D.setdefault(d['id'],[]).append(d)
reg=[r for r in csv.DictReader(open('../extraction/m2_results_i139.tsv',encoding='utf-8'),delimiter='\t') if r['E2_lt_080']!='na']
print('bai',len(D),'dang ky',len(reg),'thieu',[r['rec_id'] for r in reg if r['rec_id'] not in D],'lan chay',sum(map(len,D.values())))
g=np.random.default_rng(20261228);V=[];Wp=[];Wc=[];nc=[];pap=[]
for i,rs in D.items():
    dec=max(len(x.split('.')[-1]) for x in rs[0]['pub'].split('-'));h=.5*10**-dec
    assert rs[0]['lab']=='first'
    W1=math.log(rs[0]['hi']/rs[0]['lo']);n1=rs[0]['n']
    allv=[]
    for r in rs:
        v=np.log((r['hi']+g.uniform(-h,h,1000))/(r['lo']+g.uniform(-h,h,1000)))/(W1*math.sqrt(n1/r['n']))
        V.append(v);Wp.append(np.full(1000,1/len(rs)));Wc.append(np.ones(1000));allv.append(v)
        nc.append(math.log(r['hi']/r['lo'])/(W1*math.sqrt(n1/r['n'])))
    a=np.concatenate(allv);pap.append((i,dec,round(float(a.min()),3),round(float((a<.8).mean()),4)))
V=np.concatenate(V)
def q(v,w,p):
    o=np.argsort(v);c=np.cumsum(w[o])/w.sum();return float(v[o][np.searchsorted(c,p)])
out={}
for k,w in(('per_paper',np.concatenate(Wp)),('per_combination',np.concatenate(Wc))):
    out[k]=dict(share_below_080=float(w[V<.8].sum()/w.sum()),p5=q(V,w,.05),p95=q(V,w,.95))
out['combination_only_range']=[min(nc),max(nc)];out['papers']=pap
e=sorted(float(r['width_ratio_E2']) for r in reg);out['E2']=dict(n=len(e),below=sum(x<.8 for x in e),values=e)
json.dump(out,open('e2_nc_summary.json','w'),indent=1);print(json.dumps(out))

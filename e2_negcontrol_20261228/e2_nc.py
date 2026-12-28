import os,sys,json,csv,math,itertools
H=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,os.path.join(H,'..','tools'))
import m1_anycomb_i139 as A
C=A.C;S=C.spec_table();k=int(sys.argv[1])
R=[r for r in csv.DictReader(open(os.path.join(C.X,'m2_results_i139.tsv'),encoding='utf-8'),delimiter='\t') if r['E2_lt_080']!='na']
bad={'target','cont','quant','reported','weight'}
for r in R[k::4]:
    i=r['rec_id'];pts=A.POINTS.get(i,[])
    for c in (list(itertools.product(*[a for _,a in pts]))[:8] if pts else [()]):
        ops=[o for a in c for o in a]
        if any(o[0] in bad for o in ops):continue
        lab='; '.join(pts[j][0] for j,a in enumerate(c) if a) or 'first'
        try:
            b,_,_=A.build(i,ops);df=b['df'];w,_=C.correct_weight(i,b);df['_wc']=w
            f=C.nc.svy_logit(df,b['y'],list(b['terms']),'_wc',domain=b['domain'].fillna(False).astype(bool));t=f['table'].loc[b['target']]
            o=dict(id=i,lab=lab,lo=float(t.lo),hi=float(t.hi),n=int(f['n']),pub=r['ci_reported'],e2=r['width_ratio_E2'])
        except Exception as e:o=dict(id=i,lab=lab,error=repr(e))
        print(json.dumps(o),flush=True)

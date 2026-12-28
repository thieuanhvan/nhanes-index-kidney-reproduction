import json,glob,math,csv,os
H=os.path.dirname(os.path.abspath(__file__))
D=[json.loads(l) for f in sorted(glob.glob(H+'/persd_*.jsonl')) for l in open(f)]
def W(k,n,z=1.959963984540054):
    p=k/n;d=1+z*z/n;c=(p+z*z/2/n)/d;h=z*math.sqrt(p*(1-p)/n+z*z/4/n/n)/d;return f'{k}/{n} {100*k/n:.1f} ({100*(c-h):.1f}, {100*(c+h):.1f})'
def sig(v):
    from decimal import Decimal
    x=abs(Decimal(repr(float(v)))-1).normalize();return 0 if x==0 else len(x.as_tuple().digits)
def dec(v):
    s=repr(float(v));return len(s.split('.')[1].rstrip('0')) if '.' in s else 0
print(len(D),[d for d in D if 'error' in d]); IMP={'f6e85f9043','79f1e21c4c','d22fcf0a95','ea130293e0','fad26f18b1','9cd1df095e','cf0849f17f','30eae6044c','450ed6ebb6','ba21203b93','ea03123ab4','94132d0c1a'}
rows=[]
for d in D:
    a,b=float(d['pub']),d['rep'];dn=abs(d['n']-d['n_pub'])/d['n_pub'];rnd=round(b,dec(a))==a
    cont=d['nuniq']>10; ap=cont and sig(a)<3
    raw=abs(math.log(b/a)); out=dict(id=d['rec_id'],rank=d['rank'],pub=a,rep=round(b,4),sig=sig(a),cont=cont,applies=ap,sd=round(d['sd_w'],4),sdu=round(d['sd_u'],4),raw=round(raw,4),dsd=round(raw*d['sd_w'],4),rnd=rnd,dn=round(dn,3),null=round(abs(math.log(a))*(d['sd_w'] if ap else 1),3))
    for nm,s in(('w',d['sd_w']),('u',d['sd_u'])):
        x=raw*s if ap else raw
        out['or25'+nm]=x<=math.log(1.25) or rnd;out['or10'+nm]=x<=math.log(1.1) or rnd
        out['pass'+nm]=out['or25'+nm] and dn<=.15;out['strict'+nm]=out['or10'+nm] and dn<=.1
    out['raw25']=raw<=math.log(1.25) or rnd; out['base']=out['raw25'] and dn<=.15; out['nullpass']=out['null']<=math.log(1.25)
    out['ciex']=(d['lo']>1 if a>1 else d['hi']<1); rows.append(out)
for r in sorted(rows,key=lambda r:(-r['applies'],r['rank'])):print({k:r[k] for k in('id','rank','pub','rep','sig','cont','applies','sd','sdu','raw','dsd','rnd','dn','null','passw')})
n=len(rows);S=lambda f:sum(bool(f(r)) for r in rows)
print('base',W(S(lambda r:r['base']),n),'applies',S(lambda r:r['applies']))
for m in 'wu':print(m,'pass',W(S(lambda r:r['pass'+m]),n),'strict',W(S(lambda r:r['strict'+m]),n),'OR25',W(S(lambda r:r['or25'+m]),n),'OR10',S(lambda r:r['or10'+m]))
print('changed',[(r['id'],r['base'],r['passw']) for r in rows if r['base']!=r['passw']],'OR changed',[(r['id'],r['raw25'],r['or25w']) for r in rows if r['raw25']!=r['or25w']])
b=[r for r in rows if .8<=r['pub']<=1.25]
print('pub in .8-1.25',len(b),'OR ok',sum(r['raw25'] for r in b),'others',sum(r['raw25'] for r in rows if r not in b),n-len(b))
print('perSD null-passable all',S(lambda r:r['nullpass']),'among passw',S(lambda r:r['nullpass'] and r['passw']),'non-null-passable OR ok',S(lambda r:not r['nullpass'] and r['or25w']))
print('CI excl 1 & base',S(lambda r:r['base'] and r['ciex']),'dir ok among base',S(lambda r:r['base'] and (r['rep']-1)*(r['pub']-1)>0),'dir ok all',S(lambda r:(r['rep']-1)*(r['pub']-1)>0))
for f,l in((lambda r:r['id'] not in IMP,'nonimputing'),):
    q=[r for r in rows if f(r)];print(l,'base',W(sum(r['base'] for r in q),len(q)),'passw',W(sum(r['passw'] for r in q),len(q)),'OR25',sum(r['raw25'] for r in q))
json.dump(rows,open(H+'/persd_summary.json','w'),indent=1)
b2=list(csv.DictReader(open(H+'/../extraction/m1_b2_compare_i139.tsv'),delimiter='\t'))
print('b2 N >10% rel b1',sum(float(r['dn_b1_b2'])>.1 for r in b2),'rel pub',sum(abs(float(r['n_b1'])-float(r['n_b2']))/float(r['n_reported'])>.1 for r in b2))

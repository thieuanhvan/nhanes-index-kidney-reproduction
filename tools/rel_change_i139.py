"""Post hoc (28/12/2026): Delta_A relative to the paper's-model log OR on the common sample; CI excluding 1 before/after. Input extraction/m3/*.json."""
import json,glob,math,csv,statistics as st
L={r['rec_id']:r for r in csv.DictReader(open('extraction/labels_i139.tsv',encoding='utf-8'),delimiter='\t')}
rows=[]
for f in sorted(glob.glob('extraction/m3/*.json')):
    d=json.load(open(f))
    if not d.get('added_A') or 'A' not in d.get('full',{}):continue
    P,A=d['full']['P'],d['full']['A'];x=lambda m:abs(m['logor'])>1.96*m['se']
    rows.append(dict(id=d['rec_id'],flag=d['flag_outcome_component'],sd=d.get('target_sd'),orP=round(math.exp(P['logor']),3),orA=round(math.exp(A['logor']),3),delta=round(d['E3a_A']['delta'],4),rel=round(100*(A['logor']-P['logor'])/P['logor'],1),exP=x(P),exA=x(A),outc=(L.get(d['rec_id'])or{}).get('conditions_on_outcome','')))
for r in rows:print(r)
u=[r for r in rows if not r['flag']];e=[r for r in rows if r['exP']]
print('n',len(rows),'unflagged',len(u),'per SD',sum(r['sd'] is not None for r in rows))
print('median |rel| all',st.median(abs(r['rel']) for r in rows),'>=10%:',sum(abs(r['rel'])>=10 for r in rows),'among CI-excl-1 before',len(e),sum(abs(r['rel'])>=10 for r in e),'median',st.median(abs(r['rel']) for r in e))
print('toward null',sum(r['rel']<0 for r in rows),'lost',[r['id'] for r in rows if r['exP'] and not r['exA']],'gained',[r['id'] for r in rows if not r['exP'] and r['exA']])
print('cond on outcome',sum(bool(r['outc'].strip()) for r in rows))

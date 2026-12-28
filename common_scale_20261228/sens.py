import os,sys,json,re
H=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,os.path.join(H,"..","tools"))
import numpy as np, m23_common_i139 as C
from m3_run_i139 import cls,concepts
T,L=C.spec_table(),C.labels();B=500
CAT={"b966d3cfdc":"x","ba21203b93":"x","d22fcf0a95":"x","a906145f51":"x","9835a67923":"dobs"}
def go(rid,alt=False):
    if alt:
        f=C.lib.DIET[rid];C.lib.DIET[rid]=lambda df,reading=1:f(df,reading=2)
    b=C.load_builder(rid);df,y,terms,tgt=b["df"],b["y"],list(b["terms"]),b["target"]
    if alt:C.lib.DIET[rid]=f
    dom=b["domain"].fillna(False).astype(bool);w,_=C.correct_weight(rid,b);df["_wc"]=w
    add=[]
    for c in concepts(L[rid]["missing_A"]):add+=[t for t in C.add_concept(df,c) if t not in terms and t not in add]
    addB=[]
    for c in concepts(L[rid]["missing_B"]):addB+=[t for t in C.add_concept(df,c) if t not in terms and t not in addB]
    raw="_pni" if rid=="78c5287646" else CAT.get(rid,tgt)
    if raw=="_pni":df["_pni"]=C.lib.INDEX["PNI"][0](df)
    common=dom&df[[y]+terms+add+addB].notna().all(axis=1)&(w>0)&df[raw].notna()
    own=[t for t in terms if t==tgt or t==raw or re.match(re.escape(raw)+r"_(q|t)\d",t)]
    cov=[t for t in terms if t not in own]
    v=df.loc[common,raw].to_numpy(float);ww=w[common].to_numpy(float);m=np.average(v,weights=ww);sd=np.sqrt(np.average((v-m)**2,weights=ww));df["_S"]=(df[raw]-m)/sd
    q=np.quantile(v,[.25,.5,.75]);g=np.searchsorted(q,df[raw].to_numpy(float),side="left")
    for k in(1,2,3):df[f"_Q{k+1}"]=(g==k).astype(float)
    tz,_=C.standardise(df,tgt,common,w);own_z=[tz if t==tgt else t for t in own];red=[t for t in add if t not in("c_htn_dx","c_dm_dx")]
    M={"P":(own_z+cov,tz),"A":(own_z+cov+add,tz),"S0":(["_S"]+cov,"_S"),"SA":(["_S"]+cov+add,"_S"),"Q0":(["_Q2","_Q3","_Q4"]+cov,"_Q4"),"QA":(["_Q2","_Q3","_Q4"]+cov+add,"_Q4")}
    if red!=add and red:M["R"]=(own_z+cov+red,tz)
    keys,Mx=C.raowu_multipliers(df[df.SDMVSTRA.notna()],B,f"20261114-i139-m3:{rid}");kp={k:i for i,k in enumerate(keys)}
    rk=(df.SDMVSTRA.fillna(-1).to_numpy(np.int64)*1000+df.SDMVPSU.fillna(-1).to_numpy(np.int64))[common.to_numpy()];ki=np.array([kp[a] for a in rk])
    yy=df.loc[common,y].to_numpy(float);P={};pt={};bs={}
    for k,(ts,t) in M.items():
        ts=[a for a in ts if a==t or df.loc[common,a].nunique()>1];X=np.column_stack([np.ones(len(yy)),df.loc[common,ts].to_numpy(float)]);b0,_=C.irls(X,yy,ww);j=1+ts.index(t);P[k]=(X,j,b0);pt[k]=b0[j];bs[k]=np.full(B,np.nan)
    for i in range(B):
        wb=ww*Mx[i,ki]
        for k,(X,j,b0) in P.items():
            try:bs[k][i]=C.irls(X,yy,wb,beta0=b0,it=25,tol=1e-7)[0][j]
            except np.linalg.LinAlgError:pass
    def d(a,z):
        e=bs[a]-bs[z];e=e[np.isfinite(e)];lo,hi=np.percentile(e,[2.5,97.5]);dl=pt[a]-pt[z];s=np.nanstd(bs[z])
        return dict(base=pt[z],base_ex1=bool(abs(pt[z])>1.96*s),delta=dl,lo=lo,hi=hi,cls=cls(dl,lo,hi),rel=100*dl/pt[z],nb=len(e))
    r=dict(id=rid,alt=alt,flag=C.outcome_flag(T[rid]),n=len(yy),cat=len(own)>1 or rid in CAT or raw=="_pni",add=add,own=d("A","P"),S=d("SA","S0"),Q=d("QA","Q0"))
    r["R"]=d("R","P") if "R" in M else ("nothing left" if not red else "same as own")
    json.dump(r,open(os.path.join(H,f"sens_{rid}{'_alt' if alt else ''}.json"),"w"),default=float,indent=1);print(rid,alt,"own %.4f S %.4f Q %.4f"%(r["own"]["delta"],r["S"]["delta"],r["Q"]["delta"]),flush=True)
for a in sys.argv[1:]:
    try:go(a.split(":")[0],a.endswith(":alt"))
    except Exception as e:print(a,"ERR",repr(e),flush=True)

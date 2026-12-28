import json,glob,os,math,statistics as st
H=os.path.dirname(os.path.abspath(__file__));LG=math.log(1.1);z=1.96
def wil(k,n):p=k/n;d=1+z*z/n;c=(p+z*z/2/n)/d;h=z*math.sqrt(p*(1-p)/n+z*z/4/n/n)/d;return round(100*(c-h),1),round(100*(c+h),1)
R=[json.load(open(f)) for f in sorted(glob.glob(H+"/sens_*.json"))];M=[r for r in R if not r["alt"]];U=[r for r in M if not r["flag"]]
for r in M:
    print(r["id"],"F" if r["flag"] else "U",*(f"| {k} OR {math.exp(r[k]['base']):.3f}->{math.exp(r[k]['base']+r[k]['delta']):.3f} d {r[k]['delta']:.4f} [{r[k]['lo']:.4f};{r[k]['hi']:.4f}] {r[k]['cls'][:5]} rel {r[k]['rel']:.0f}%{'*' if r[k]['base_ex1'] else ''}" for k in("own","S","Q")),"| R",r["R"] if isinstance(r["R"],str) else round(r["R"]["delta"],4))
for nm,S in(("all",M),("unflagged",U)):
    for k in("own","S","Q"):
        ins=sum(r[k]["lo"]>-LG and r[k]["hi"]<LG for r in S);a=[abs(r[k]["delta"]) for r in S]
        print(nm,k,"n",len(S),"inside",ins,wil(ins,len(S)),"firm",sum(r[k]["cls"]=="firm_positive" for r in S),"point",sum(r[k]["cls"]=="point_positive" for r in S),"max",round(max(a),4),"med",round(st.median(a),4),"rel>=10",sum(abs(r[k]["rel"])>=10 for r in S),"medrel",round(st.median(abs(r[k]["rel"]) for r in S),1))
print("alt",[{k:r[k] for k in("own","S","Q")} for r in R if r["alt"]])

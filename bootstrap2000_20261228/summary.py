import json,glob,os,math
H=os.path.dirname(os.path.abspath(__file__));L=math.log(1.10);R=[]
for f in sorted(glob.glob(H+"/boot2000/*.json")):
    n=json.load(open(f,encoding="utf-8"));o=json.load(open(H+"/../extraction/m3/"+os.path.basename(f),encoding="utf-8"))
    if n["status"]!="run":print("ERROR",f,n);continue
    for k in ("E3a_A","E3a_B"):
        if "delta" in n[k]:
            a,b=o[k],n[k];assert abs(a["delta"]-b["delta"])<1e-9
            R.append((k,n["rec_id"],bool(n["flag_outcome_component"]),a,b))
for k in ("E3a_A","E3a_B"):
    r=[x for x in R if x[0]==k];ins=lambda e:e["lo"]>-L and e["hi"]<L
    sh=[max(abs(x[3]["lo"]-x[4]["lo"]),abs(x[3]["hi"]-x[4]["hi"])) for x in r]
    u=[x for x in r if not x[2]]
    print(k,"papers",len(r),"class changes",[(x[1],x[3]["class"],x[4]["class"]) for x in r if x[3]["class"]!=x[4]["class"]],"firm",sum(x[4]["class"]=="firm_positive" for x in r),"unflagged",len(u),"within +-log1.10, B500 and B2000",sum(ins(x[3]) for x in u),sum(ins(x[4]) for x in u),"largest shift of a CI limit",round(max(sh),4),"median",round(sorted(sh)[len(sh)//2],4),"n_boot min",min(x[4]["n_boot"] for x in r))

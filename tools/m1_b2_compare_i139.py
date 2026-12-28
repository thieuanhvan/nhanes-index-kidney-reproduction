"""Compare first and independent second builders for the 25 non-reproduced papers (post hoc, 10/12/2026).
Writes extraction/m1_b2_compare_i139.tsv and prints a summary."""
import csv, math, os, json, sys
sys.stdout.reconfigure(encoding="utf-8")
X = "extraction"
rd = lambda f: {r["rec_id"]: r for r in csv.DictReader(open(os.path.join(X, f), encoding="utf-8"), delimiter="\t")}
a, b = rd("m1_results_i139.tsv"), rd("m1_results_b2_i139.tsv")
cause = {}
p = os.path.join(X, "m1_fail_causes_i139.tsv")
if os.path.exists(p):
    for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
        cause[r["rec_id"]] = r
out = []
for rid in sorted(b):
    A, B = a[rid], b[rid]
    oa, ob, orep = float(A["or_repro"]), float(B["or_repro"]), float(A["or_reported"])
    na, nb, nrep = float(A["n_repro"]), float(B["n_repro"]), float(A["n_reported"])
    out.append(dict(rec_id=rid, rank_b1=A["rank"], rank_b2=B["rank"], or_reported=orep, or_b1=oa, or_b2=ob,
                    n_reported=int(nrep), n_b1=int(na), n_b2=int(nb),
                    dlog_b1_b2=abs(math.log(oa) - math.log(ob)), dn_b1_b2=abs(na - nb) / nrep,
                    or_ok_b1=abs(math.log(oa / orep)) <= math.log(1.25), or_ok_b2=abs(math.log(ob / orep)) <= math.log(1.25),
                    n_ok_b1=abs(na - nrep) / nrep <= .15, n_ok_b2=abs(nb - nrep) / nrep <= .15,
                    cause_b1=(cause.get(rid) or {}).get("cause", "")))
with open(os.path.join(X, "m1_b2_compare_i139.tsv"), "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
for r in out:
    print(r["rec_id"], r["rank_b2"], f'OR {r["or_reported"]} b1 {r["or_b1"]:.3g} b2 {r["or_b2"]:.3g} | N {r["n_reported"]} b1 {r["n_b1"]} b2 {r["n_b2"]} | dlog {r["dlog_b1_b2"]:.3f} | {r["cause_b1"]}')
pass2 = sum(r["rank_b2"] != "fail" for r in out)
agree_or = sum(r["dlog_b1_b2"] <= math.log(1.10) for r in out)
print(json.dumps(dict(n=len(out), b2_pass=pass2, or_within10_b1b2=agree_or,
  b2_or_ok=sum(r["or_ok_b2"] for r in out), b2_n_ok=sum(r["n_ok_b2"] for r in out),
  both_or_ok=sum(r["or_ok_b1"] and r["or_ok_b2"] for r in out))))

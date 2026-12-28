"""I139 E2 sensitivity (post hoc, blind review 10/12/2026 of the JEBM v10 manuscript).
For every M1 strict/near-pass paper with a published CI of non-zero width, recompute the E2 width ratio
    published log-CI width / correct-design log-CI width
under three variants:
  main      : as m2_run_i139.py (correct weight by rule 1, correct-design width rescaled by sqrt(n_repro / n_published))
  noresc    : same reference fit, no sqrt(N) rescaling
  diet2d    : dietary papers only change: reference weight = WTDR2D when both recalls are valid (WTDR2D > 0),
              else WTDRD1 (each pooled as in m23_common.diet_weight); rescaled as in main
Reading of E2 as registered: "there is a problem" when the lower Wilson bound of the proportion with ratio < 0.80
exceeds 10%.
Usage: python -I tools/e2_sens_i139.py   -> extraction/e2_sens_i139.tsv and extraction/e2_sens_i139.json"""
import os, sys, csv, json, math
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m23_common_i139 as C
lib, nc, nx = C.lib, C.nc, C.nx


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, c - h), min(1.0, c + h)


def diet_weight_2d(df):
    """Two-day dietary weight (WTDR2D) where both recalls are valid, day-1 weight otherwise. Starts from
    C.diet_weight (day-1 weights, 4-year weight for 1999-2002, which have one recall) and replaces 2003+ rows that have
    WTDR2D > 0 by WTDR2D with the same pooling factor."""
    cyc = list(dict.fromkeys(df.cycle))
    total = sum(nc.CYCLES[c][4] for c in cyc)
    w = C.diet_weight(df).copy()
    w2 = lib.raw(df, nx.STEMS["DIET1"], ["WTDR2D", "WTDR2DPP"])
    for c in cyc:
        if c in ("1999-2000", "2001-2002"):
            continue
        m = (df.cycle == c) & (w2.fillna(0) > 0)
        f = 3.2 / total if c == "2017-2020" else 2 / total
        w[m] = w2[m] * f
    return w


def width(df, y, terms, wcol, dom, tgt):
    f = nc.svy_logit(df, y, terms, wcol, domain=dom)
    t = f["table"].loc[tgt]
    return math.log(float(t.hi)) - math.log(float(t.lo)), f["n"]


def main():
    m1 = [r for r in csv.DictReader(open(os.path.join(C.X, "m1_results_i139.tsv"), encoding="utf-8"), delimiter="\t")
          if r["rank"] in ("strict_pass", "near_pass")]
    S = C.spec_table()
    rows = []
    for r in m1:
        rid = r["rec_id"]
        sp = S[rid]
        l, h, nr = float(sp["ci_low"]), float(sp["ci_high"]), float(sp["n_analytic"])
        wr = math.log(h) - math.log(l)
        if wr <= 0:
            continue
        b = C.load_builder(rid)
        df, y, terms, tgt = b["df"], b["y"], list(b["terms"]), b["target"]
        dom = b["domain"].fillna(False).astype(bool)
        wc, kind = C.correct_weight(rid, b)
        df["_wc"] = wc
        wc_w, n = width(df, y, terms, "_wc", dom, tgt)
        row = {"rec_id": rid, "weight_kind": kind, "n_published": int(nr), "n_repro": n,
               "ratio_main": wr / (wc_w * math.sqrt(n / nr)), "ratio_noresc": wr / wc_w}
        if kind == "diet_day1":
            df["_w2"] = diet_weight_2d(df)
            w2_w, n2 = width(df, y, terms, "_w2", dom, tgt)
            row["ratio_diet2d"] = wr / (w2_w * math.sqrt(n2 / nr))
            row["n_repro_diet2d"] = n2
        else:
            row["ratio_diet2d"] = row["ratio_main"]
            row["n_repro_diet2d"] = n
        rows.append(row)
        print(rid, kind, {k: round(v, 4) for k, v in row.items() if k.startswith("ratio")}, flush=True)
    summ = {}
    for v in ("ratio_main", "ratio_noresc", "ratio_diet2d"):
        k = sum(r[v] < 0.80 for r in rows)
        lo, hi = wilson(k, len(rows))
        summ[v] = {"k": k, "n": len(rows), "lo": lo, "hi": hi, "reading": "there is a problem" if lo > 0.10 else "inconclusive"}
    with open(os.path.join(C.X, "e2_sens_i139.tsv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    json.dump(summ, open(os.path.join(C.X, "e2_sens_i139.json"), "w", encoding="utf-8"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()

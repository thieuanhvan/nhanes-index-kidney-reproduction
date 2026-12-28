"""Counts of the two implementations over the 42 testable papers (post hoc, 28 December 2026).

Usage: python -I tools/m1_b2_all_summary_i139.py
"""
import csv, math, os
X = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "extraction")


def rd(f):
    with open(os.path.join(X, f), encoding="utf-8") as fh:
        return {r["rec_id"]: r for r in csv.DictReader(fh, delimiter="\t")}


def wilson(k, n, z=1.959964):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / 2 / n) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / d
    return "%d/%d = %.4f [%.4f; %.4f]" % (k, n, p, c - h, c + h)


second = rd("m1_results_b2_i139.tsv"); second.update(rd("m1_results_b2_ext_i139.tsv"))
first = {k: v for k, v in rd("m1_results_i139.tsv").items() if k in second}
n = len(second); assert n == len(first) == 42
ok = lambda r: r["rank"] in ("near_pass", "strict_pass")
lr = lambda a, b: abs(math.log(float(a) / float(b)))
for name, T in (("first", first), ("second", second)):
    print(name, "reproduced", wilson(sum(map(ok, T.values())), n),
          "| closely", wilson(sum(r["rank"] == "strict_pass" for r in T.values()), n),
          "| OR only", wilson(sum(lr(r["or_repro"], r["or_reported"]) <= math.log(1.25) for r in T.values()), n))
both = sum(ok(first[k]) and ok(second[k]) for k in second)
print("both", wilson(both, n), "| either", wilson(sum(ok(first[k]) or ok(second[k]) for k in second), n))
print("same class", sum(ok(first[k]) == ok(second[k]) for k in second),
      "| OR within 1.10", sum(lr(first[k]["or_repro"], second[k]["or_repro"]) <= math.log(1.10) for k in second),
      "| N differs by >10% of published N", sum(abs(float(first[k]["n_repro"]) - float(second[k]["n_repro"])) > 0.1 * float(first[k]["n_reported"]) for k in second))

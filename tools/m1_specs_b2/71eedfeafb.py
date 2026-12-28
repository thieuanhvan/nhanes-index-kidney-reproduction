"""M1 second builder (b2), 71eedfeafb (source withheld). OBS and CKD, overweight adults.
Spec: OBS per 1 unit, CKD = eGFR < 60 or ACR > 30 mg/g, Model 3, NHANES 1999-2018, age >= 20, BMI >= 25, not pregnant.
"""
import numpy as np
import pandas as pd

REC_ID = "71eedfeafb"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010",
          "2011-2012", "2013-2014", "2015-2016", "2017-2018"]
RASI = r"benazepril|captopril|enalapril|fosinopril|lisinopril|moexipril|perindopril|quinapril|ramipril|trandolapril|sartan"
NSAID = (r"^(?!.*(?:ophthalmic|topical|nasal)).*(?:ibuprofen|naproxen|diclofenac|celecoxib|rofecoxib|valdecoxib|meloxicam|"
         r"indomethacin|etodolac|nabumetone|piroxicam|sulindac|ketorolac|ketoprofen|oxaprozin|flurbiprofen|fenoprofen|"
         r"tolmetin|mefenamic|meclofenamate)")


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def _rx(lib, df, pattern):
    """lib.rx_any, plus 1999-2002 where the drug name column is RXD240B instead of RXDDRUG."""
    out = lib.rx_any(df, pattern)
    for c in ("1999-2000", "2001-2002"):
        x = lib._read(c, lib.stems("RXQ_RX")[c])
        names = x["RXD240B"].map(lambda v: v.decode("latin-1") if isinstance(v, bytes) else str(v))
        hit = names.str.contains(pattern, case=False, regex=True).groupby(x["SEQN"]).any().astype(float)
        m = (df.cycle == c).to_numpy()
        out[m] = hit.reindex(df.loc[m, "SEQN"]).to_numpy(float)
    return out


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.DIET[REC_ID](df, reading=1)
    e = df.egfr_ckdepi2009
    df["y"] = ((e < 60) | (df.uacr > 30)).astype(float).where(e.notna() & df.uacr.notna())

    df["race4"] = df.race1.replace({"other_hispanic": "other", "other_multi": "other"})
    df["hs_plus"] = _flag(df, df.educ3.isin(["hs_ged", "gt_hs"]), df.educ3.notna())
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["married"] = _flag(df, mar.isin([1, 6]), mar.isin([1, 2, 3, 4, 5, 6]))
    df["htn_cov"] = df["hypertension_any_140"]
    chol_rx = lib.raw(df, s("BPQ"), "BPQ100D")
    hdl_low = ((df.female == 0) & (df.hdl <= 40)) | ((df.female == 1) & (df.hdl <= 50))
    pos = (df.tg >= 150) | (df.tc >= 200) | (df.ldl >= 130) | hdl_low | (chol_rx == 1)
    df["hyperlip"] = _flag(df, pos, df.tc.notna() & df.hdl.notna())
    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = ((df.DIQ010 == 1) | (df.hba1c >= 6.5) | (df.glucose >= 126) | (df.glucose_serum >= 200) | (ogtt >= 200)
           | (df.DIQ050 == 1) | (pills == 1))
    df["dm_cov"] = _flag(df, pos, df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose.notna())
    q = df[["MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"]]
    df["ascvd"] = _flag(df, (q == 1).any(axis=1), q.isin([1, 2]).all(axis=1))
    df["rasi"] = _rx(lib, df, RASI)
    df["nsaid"] = _rx(lib, df, NSAID)

    terms = ["x"] + lib.dummies(df, "race4", "nh_white")
    terms += ["age", "female", "hs_plus", "married", "htn_cov", "hyperlip", "ascvd", "dm_cov", "rasi", "nsaid"]
    df["w"] = lib.pooled_weight(df, "mec")
    dom = (df.age >= 20) & (df.bmi >= 25) & (df.pregnant != 1) & df.x.notna() & df.y.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "effect measure": "OR from logistic regression (reading_1)",
                "eGFR equation": "CKD-EPI 2009 with race (reading_1)",
                "exposure": "OBS per 1 unit, lib.DIET reading 1 (at least 19 of 20 components)",
                "outcome": "eGFR < 60 or ACR > 30; both measures required",
                "age": "continuous (Table 1 mean)",
                "race": "4 groups of Table 1 (White, Black, Mexican American, other)",
                "education": "below high school vs high school and above (Methods)",
                "marital status": "married or living with partner vs not",
                "hyperlipidemia": "fasting TG >= 150, TC >= 200, LDL >= 130, HDL <= 40 men / <= 50 women, or BPQ100D = 1; 0 needs TC and HDL measured, absent fasting TG/LDL counts as not met",
                "diabetes": "diagnosis, HbA1c >= 6.5, fasting glucose >= 126, random (biochemistry) glucose >= 200, OGTT >= 200, pills or insulin",
                "ASCVD": "MCQ160C, D, E, F any yes; 0 needs all four answered no (heart failure not in the paper's list)",
                "RASI": "ACE inhibitors and ARBs by drug name in RXQ_RX, combinations included; aliskiren not counted",
                "NSAID": "non-salicylate prescription NSAIDs incl. COX-2 inhibitors by name, no aspirin or salicylates (separate Multum class), no ophthalmic, topical or nasal forms",
                "weights": "variable not named; MEC weight with the 4-year weight for 1999-2002"},
            "notes": "second independent builder (b2), written before first execution. Post-run technical fix: rasi and nsaid were "
                     "all missing in 1999-2002 because the drug name column there is RXD240B, not RXDDRUG; the column is now read, "
                     "same drug list, no reading changed"}

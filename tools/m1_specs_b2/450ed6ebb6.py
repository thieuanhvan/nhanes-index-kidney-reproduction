"""M1 second builder (b2), 450ed6ebb6 (source withheld). RC and DKD.
Spec: RC quartiles Q4 vs Q1, Model 3, NHANES 2015-2016 + 2017-2020 (P cycle), NHANES weights. Sources:
fulltext_txt/450ed6ebb6.txt Study population, Assessment of RC, Outcome (DKD), Covariates, Statistical analysis, Table 1.
"""
import numpy as np

REC_ID = "450ed6ebb6"
CYCLES = ["2015-2016", "2017-2020"]


def build(lib):
    df = lib.table(CYCLES)
    s = lambda b: lib.stems(b)
    df["x"] = lib.INDEX["RC"][0](df)
    egfr = df.egfr_ckdepi2009
    dm = df.dx_diabetes
    ok = df.uacr.notna() & egfr.notna() & dm.notna()
    df["y"] = ((dm == 1) & ((df.uacr >= 30) | (egfr <= 60))).astype(float).where(ok)
    dom = ((df.age >= 20) & (df.pregnant != 1) & df.x.notna() & df.crp_mgL.notna() & ok)
    q, cuts = lib.quantile_dummies(df, "x", dom, k=4, prefix="x_q")
    # covariates: age, gender, race, education, marital status, PIR, smoking, drinking, BMI, hypertension, diabetes duration
    df["educ_gths"] = df.educ_raw.isin([4, 5]).astype(float).where(df.educ_raw.isin([1, 2, 3, 4, 5]))
    marl = lib.raw(df, s("DEMO"), "DMDMARTL")
    marz = lib.raw(df, s("DEMO"), "DMDMARTZ")
    known = marl.isin([1, 2, 3, 4, 5, 6]) | marz.isin([1, 2, 3])
    df["married"] = ((marl == 1) | (marz == 1)).astype(float).where(known)
    df["pir_ge1"] = (df.pir >= 1).astype(float).where(df.pir.notna())
    df["smoke"] = (df.SMQ020 == 1).astype(float).where(df.SMQ020.isin([1, 2]))
    alq = lib.raw(df, s("ALQ"), ["ALQ101", "ALQ111"])
    df["drink"] = (alq == 1).astype(float).where(alq.isin([1, 2]))
    htn = (df.BPQ020 == 1) | (df.sbp >= 140) | (df.dbp >= 90)
    df["htn"] = htn.astype(float).where(htn | df.BPQ020.isin([1, 2]) | (df.sbp.notna() & df.dbp.notna()))
    # diabetes duration = age - age at diagnosis (DID040; 666 '< 1 year' -> 0); missing (incl. no diagnosed diabetes)
    # imputed by na.roughfix = median of observed values in the analytic population, as the paper did
    adx = lib.raw(df, s("DIQ"), "DID040")
    adx = adx.where(adx != 666, 0.0).where(lambda v: v < 777)
    dur = (df.age - adx).where(df.DIQ010 == 1)
    med = float(dur[dom & dur.notna()].median())
    df["dm_dur"] = dur.fillna(med)
    terms = q + ["age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += ["educ_gths", "married", "pir_ge1", "smoke", "drink", "bmi", "htn", "dm_dur"]
    df["w"] = lib.pooled_weight(df, "fasting")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x_q4", "weight": "w",
            "readings": {
                "estimate": "RC Q4 vs Q1 Model 3 (reading_1 of both RC/RCII and category/per-SD points)",
                "DKD definition": "Methods: diagnosed diabetes and (ACR >= 30 or eGFR <= 60) (reading_1)",
                "population": "general adult population (Table 1: 17% DKD, HbA1c 5.54 in non-DKD); not restricted to diabetes",
                "diabetes": "'confirmed diagnosis' = DIQ010 == 1 (borderline = no); diabetes status must be known",
                "eGFR": "CKD-EPI 2009 with race (formula printed with 141 and 1.159 if black)",
                "quartiles": "unweighted, cut on domain",
                "exclusions": "age < 20, pregnant, missing eGFR/ACR/Scr/diabetes status/hs-CRP/TC/HDL/LDL",
                "weight": "fasting subsample weight (LDL-C), pooled 2015-2016 and P cycle",
                "race": "RIDRETH1 5 groups (Table 1)",
                "education": "<= high school (DMDEDUC2 1-3) vs > high school",
                "marital": "married vs other; P cycle DMDMARTZ 1 = married or living with partner (not separable)",
                "PIR": "< 1 vs >= 1",
                "smoking": "yes = smoked >= 100 cigarettes (SMQ020)",
                "drinking": "yes = ALQ101 >= 12 drinks/1 yr (2015-2016), ALQ111 ever drank (P cycle)",
                "hypertension": "BPQ020 diagnosis or SBP >= 140 or DBP >= 90",
                "diabetes duration": "age - DID040; missing values (structural for non-diabetic) median-imputed as the paper's na.roughfix, because complete case would remove all non-diabetic participants; other covariates complete case",
                "BMI, age": "continuous (Table 1 means)",
            },
            "notes": f"b2 builder. RC quartile cuts {[round(c, 2) for c in cuts]}; duration median {round(med, 1)}."}

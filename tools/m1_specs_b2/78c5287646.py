"""M1 second builder (b2), 78c5287646 (source withheld). PNI group and DKD in T2DM.
Spec: PNI > 50.5 vs <= 50.5, DKD = UACR > 30 mg/g and/or eGFR < 60, Table 5 multivariate, NHANES 2013-2018, age >= 18.
"""
import numpy as np
import pandas as pd

REC_ID = "78c5287646"
CYCLES = ["2013-2014", "2015-2016", "2017-2018"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    import diet_indices_i139 as di
    df = lib.table(CYCLES)
    s = lib.stems
    pni = lib.INDEX["PNI"][0](df)
    df["x"] = (pni > 50.5).astype(float).where(pni.notna())
    e = df.egfr_ckdepi2009
    df["y"] = ((e < 60) | (df.uacr > 30)).astype(float).where(e.notna() & df.uacr.notna())

    d = di.diet(df, "day1")
    dii = di.dii(d, di.DII28)
    df["dii_pos"] = (dii > 0).astype(float).where(dii.notna())
    df["energy_kg"] = d["kcal"] / df.weight
    df["dpi"] = d["prot"] / df.weight
    df["male"] = 1 - df.female
    df["nhw"] = (df.race1 == "nh_white").astype(float).where(df.race1.notna())
    df["eversmk"] = _flag(df, df.smoking.isin(["former", "current"]), df.smoking.notna())
    pos = (df.BPQ020 == 1) | (df.BPQ_med_now == 1) | (df.sbp > 140) | (df.dbp > 90)
    df["htn_cov"] = _flag(df, pos, df.BPQ020.isin([1, 2]) | (df.sbp.notna() & df.dbp.notna()))
    ua = df.uric_acid * 59.48   # mg/dL to umol/L
    df["hyperuric"] = _flag(df, ((df.female == 0) & (ua >= 420)) | ((df.female == 1) & (ua >= 360)), ua.notna())
    df["tg_mmol"] = df.tg_serum / 88.57
    df["hypoalb"] = _flag(df, df.albumin_serum * 10 < 35, df.albumin_serum.notna())
    hb = df.hgb * 10
    df["anemia"] = _flag(df, ((df.female == 0) & (hb < 130)) | ((df.female == 1) & (hb < 120)), hb.notna())

    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    dm = ((df.DIQ010 == 1) | (df.DIQ050 == 1) | (pills == 1) | (df.hba1c >= 6.5) | (df.glucose >= 126)
          | (df.glucose_serum >= 200))
    agedx = lib.raw(df, s("DIQ"), "DID040").replace({666: 0}).where(lambda v: v < 120)
    t1 = (df.DIQ010 == 1) & (agedx < 30) & (df.DIQ050 == 1) & (pills != 1)
    dom = ((df.age >= 18) & (df.pregnant != 1) & dm & ~t1 & d["kcal"].notna() & df.hba1c.notna()
           & df.x.notna() & df.y.notna())
    terms = ["x", "age", "male", "nhw", "eversmk", "htn_cov", "dii_pos", "energy_kg", "dpi", "hyperuric", "hba1c",
             "tg_mmol", "hypoalb", "anemia", "lymph_n"]
    df["w"] = lib.pooled_weight(df, "mec")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "analytic sample": "participants with T2DM (reading_1, n 2720)",
                "covariates": "the 14 footnote variables (reading_1), lymphocyte included, coded as the rows of Table 5",
                "cut point": "PNI > 50.5 vs <= 50.5",
                "eGFR equation": "CKD-EPI 2009 with race (version not stated)",
                "diabetes": "diagnosis, pills or insulin, HbA1c >= 6.5, fasting glucose >= 126, random (biochemistry) glucose >= 200 mg/dL",
                "type 1 exclusion": "diagnosed diabetes, age at diagnosis (DID040) < 30 and insulin without oral pills",
                "mortality data": "linked mortality file is not among the project's CDC files; the exclusion 'without mortality data' is not applied",
                "dietary data": "valid day-1 recall; DII, energy and protein from day 1 (days not stated), DII with the 28 NHANES parameters (Shivappa 2014 constants), group DII > 0",
                "race": "non-Hispanic White yes/no (Table 5)",
                "smoking": "ever (former or current) vs never (Table 1: smoking 42.31 = former + current)",
                "hypertension": "self-report, medication, mean SBP > 140 or DBP > 90 (strict, as written)",
                "energy and protein": "kcal/kg/d and g/kg/d with measured weight",
                "hyperuricemia": ">= 420 umol/L men, >= 360 women (factor 59.48)",
                "triglyceride": "biochemistry-panel TG (LBXSTR) in mmol/L, since no fasting subsample is mentioned and TG covers the whole sample",
                "weights": "2-year weight / 3, variable not named; MEC weight"},
            "notes": "second independent builder (b2), written before first execution"}

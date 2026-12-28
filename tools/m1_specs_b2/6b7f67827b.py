"""M1 second builder (b2), 6b7f67827b (source withheld). NTI (NLR x TyG) and CKD, hypertensive adults.
Spec: NHANES part, NTI per 1 unit, Model 2, NHANES 1999-March 2020, fasting subsample weights.
"""
import numpy as np
import pandas as pd

REC_ID = "6b7f67827b"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010",
          "2011-2012", "2013-2014", "2015-2016", "2017-2020"]


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    x = lib.INDEX["NTI"][0](df).replace([np.inf, -np.inf], np.nan)
    df["x"] = x.where(x > 0)
    # CKD: eGFR < 60 or UACR >= 30; unascertainable when no observed criterion is positive and one is missing
    e, u = df.egfr_ckdepi2009, df.uacr
    df["y"] = pd.Series(np.where((e < 60) | (u >= 30), 1.0, np.where(e.notna() & u.notna(), 0.0, np.nan)), index=df.index)

    df["other_race"] = (df.race1 != "nh_white").astype(float).where(df.race1.notna())
    df["educ"] = df.educ3.map({"lt_hs": "below_hs", "hs_ged": "hs_or_above", "gt_hs": "hs_or_above"}).fillna("unknown").astype(object)
    mar = lib.raw(df, s("DEMO"), ["DMDMARTL", "DMDMARTZ"])
    df["married"] = (mar == 1).astype(float)
    df["smoke"] = df.smoking.fillna("unknown").astype(object)
    freq = lib.raw(df, s("ALQ"), "ALQ120Q")
    freq = freq.where(~freq.isin([777, 999]))
    a121 = lib.raw(df, s("ALQ"), "ALQ121")
    df["drink_now"] = ((freq >= 1) | ((a121 >= 1) & (a121 <= 10))).astype(float)
    # diabetes: FPG >= 126, HbA1c >= 6.5, diagnosis, insulin or oral drug; unknown = nothing positive and an item missing
    oral = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = (df.glucose >= 126) | (df.hba1c >= 6.5) | (df.DIQ010 == 1) | (df.DIQ050 == 1) | (oral == 1)
    obs = df.DIQ010.notna() & df.hba1c.notna() & df.glucose.notna()
    df["dm"] = pd.Series(np.select([pos, obs], ["yes", "no"], default="unknown"), index=df.index).astype(object)
    df["hf"] = pd.Series(np.select([df.MCQ160B == 1, df.MCQ160B == 2], ["yes", "no"], default="unknown"), index=df.index).astype(object)

    terms = ["x", "age", "female", "other_race"]
    terms += lib.dummies(df, "educ", "below_hs")
    terms += ["married"]
    terms += lib.dummies(df, "smoke", "never")
    terms += ["drink_now", "bmi", "sbp"]
    terms += lib.dummies(df, "dm", "no")
    terms += lib.dummies(df, "hf", "no")

    df["w"] = lib.pooled_weight(df, "fasting")
    dialysis = lib.raw(df, s("KIQ_U"), "KIQ025") == 1
    dom = (df.age >= 20) & (df.hypertension_any_140 == 1) & df.x.notna() & df.y.notna() & ~dialysis & (df.w > 0)
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "cohort": "NHANES part, Model 2, per 1 unit (reading_1)",
                "eGFR equation": "not stated for NHANES (reading_1); CKD-EPI 2009 with race by the brief's rule 5",
                "CKD ascertainment": "one observed positive criterion is enough; unascertainable = no positive criterion and eGFR or UACR missing",
                "hypertension": "mean SBP >= 140 or DBP >= 90, self-report, or current medication (hypertension_any_140)",
                "dialysis": "KIQ025 == 1 excluded; the item has no public file in 1999-2000, so nobody is excluded there",
                "unknown levels": "Table 2 keeps an Unknown level for education, smoking, diabetes and heart failure, entered as own dummies",
                "marital status": "married = code 1 (DMDMARTL; DMDMARTZ 2017-2020, where code 1 merges living with partner); all others and missing = other, since Table 2 has no Unknown level",
                "drinking": "current = any drinking in the past 12 months (ALQ120Q >= 1; ALQ121 1-10 in 2017-2020); others and missing = non-current, since Table 2 has no Unknown level",
                "diabetes": "as written; DIQ010 already leaves out diabetes only in pregnancy; unknown = no positive criterion and DIQ010, HbA1c or glucose missing",
                "race": "non-Hispanic White vs other",
                "weights": "WTSAF4YR (1999-2002), WTSAF2YR, WTSAFPRP in proportion to years, 21.2 years in all"},
            "notes": "second independent builder (b2), written before first execution; the paper used no multiple imputation"}

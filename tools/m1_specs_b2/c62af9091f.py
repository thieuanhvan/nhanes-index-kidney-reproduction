"""M1 second builder (b2), c62af9091f (source withheld). CALLY index and CKD, US cohort.
Spec: CALLY per 1 unit, CKD (eGFR < 60 or UACR >= 30), Model 3, NHANES 1999-2010, no weighting reported.
"""
import numpy as np
import pandas as pd

REC_ID = "c62af9091f"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["CALLY_gdL"][0](df).replace([np.inf, -np.inf], np.nan)
    df["y"] = df["ckd_2009"]

    df["race4"] = df.race1.replace({"other_hispanic": "other", "other_multi": "other"}).astype(object)
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["cohab"] = _flag(df, mar.isin([1, 6]), mar.isin([1, 2, 3, 4, 5, 6]))
    df["smoke"] = _flag(df, df.SMQ020 == 1, df.SMQ020.isin([1, 2]))
    y12 = lib.raw(df, s("ALQ"), ["ALQ101", "ALD100", "ALQ100"])
    df["alcohol"] = _flag(df, y12 == 1, y12.isin([1, 2]))
    oral = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = (df.DIQ010 == 1) | (df.DIQ050 == 1) | (oral == 1) | (df.hba1c >= 6.5) | (df.glucose >= 126)
    df["dm"] = _flag(df, pos, df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose.notna())
    pos = (df.tc >= 200) | (df.tg >= 150) | (df.hdl < np.where(df.female == 1, 50, 40)) | (df.ldl >= 130)
    df["dyslip"] = _flag(df, pos, df.tc.notna() & df.hdl.notna())
    df["obese"] = (df.bmi >= 28).astype(float).where(df.bmi.notna())

    terms = ["x", "female", "age"]
    terms += lib.dummies(df, "race4", "mexican_american")
    terms += ["cohab", "smoke", "alcohol", "hypertension_any_140", "dm", "dyslip", "obese"]

    dom = (df.age >= 20) & (df.pregnant != 1) & df.x.notna() & df.uacr.notna() & df.egfr_ckdepi2009.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": None,
            "readings": {
                "eGFR equation": "CKD-EPI, version not stated (reading_1); 2009 with race by the brief's rule 5",
                "weights": "none: the paper mentions no survey weighting or design",
                "CKD duration": "'sustained for more than 3 months' cannot be checked in NHANES, single measurement used",
                "race": "4 groups; other race = other Hispanic plus other/multiracial",
                "marital status": "cohabitation = married or living with partner (DMDMARTL 1, 6), solitude = 2-5",
                "smoking": "yes = SMQ020 == 1 (100 cigarettes in lifetime); definition not stated, Table 1 share 49.0 %",
                "alcohol": "yes = at least 12 drinks in any one year (ALQ100, ALD100, ALQ101); definition not stated, Table 1 share 70.5 %",
                "hypertension": "diagnosis, SBP >= 140 or DBP >= 90, or current medication (text: composite criteria)",
                "diabetes": "diagnosis, insulin or oral drug, HbA1c >= 6.5, FPG >= 126 mg/dL",
                "dyslipidemia": "any one of TC >= 200, TG >= 150, HDL < 50 women / < 40 men, LDL >= 130; TG and LDL from the fasting files where measured; 0 needs TC and HDL observed",
                "obesity": "BMI >= 28 kg/m2 as written"},
            "notes": "second independent builder (b2), written before first execution"}

"""M1 second builder (b2), ea130293e0 (source withheld).
Spec: RA = RDW (%) / albumin (g/dL), continuous per 1 dL/g, DKD in diabetes (eGFR < 60 CKD-EPI or UACR >= 30 mg/g),
Model 3 (reading_1: Model 2 + BMI, blood pressure, lipid profile, renal function parameters), NHANES cohort
(reading_1), 2011-2018, weighted.
Sources (fulltext_txt/ea130293e0.txt): population "Study design and populations", diabetes and DKD "Endpoint definition",
covariates "Covariates", models and weights "Statistical analysis", codings Table 1.
"""
import numpy as np
import pandas as pd

REC_ID = "ea130293e0"
CYCLES = ["2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["RAR"][0](df).replace([np.inf, -np.inf], np.nan)
    e = df.egfr_ckdepi2009
    df["y"] = ((df.uacr >= 30) | (e < 60)).astype(float).where(df.uacr.notna() & e.notna())

    # diabetes: HbA1c >= 6.5, FPG >= 7.0 mmol/L, OGTT 2-h >= 11.1 mmol/L, physician diagnosis, insulin or oral agents
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    df["dm"] = ((df.hba1c >= 6.5) | (df.glucose >= 126) | (ogtt >= 200) | (df.DIQ010 == 1) | (df.DIQ050 == 1)
                | (pills == 1)).astype(float)
    # BMI: Table 1 categories underweight <18.5, normal 18.5-<25, overweight 25-<30, obese >=30
    b = df.bmi
    df["bmi4"] = np.select([b < 18.5, b < 25, b < 30, b >= 30], ["under", "normal", "over", "obese"], default="").astype(object)
    df.loc[b.isna(), "bmi4"] = np.nan

    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += lib.dummies(df, "smoking", "never")
    terms += lib.dummies(df, "bmi4", "normal")
    terms += ["sbp", "dbp", "hdl", "ldl", "scr", "bun", "uric_acid"]
    df["w"] = lib.pooled_weight(df, "fasting")
    dom = (df.age >= 18) & (df.dm == 1) & df.x.notna() & df.uacr.notna() & e.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "Model 3 covariates": "reading_1: Model 2 (age, sex, race, education, smoking) + BMI, blood pressure, lipid profile, renal function parameters; 'etc.' adds nothing unnamed",
                "cohort": "NHANES (reading_1)",
                "blood pressure": "mean SBP and mean DBP, continuous (measured blood pressure, literal)",
                "lipid profile": "HDL-C and LDL-C, the lipids the paper's Covariates section names",
                "renal function parameters": "Scr, BUN, serum uric acid as named in the Covariates section (eGFR not added: outcome component and named only in the PSM list)",
                "diabetes (domain)": "HbA1c >= 6.5 or FPG >= 126 mg/dL or OGTT >= 200 mg/dL (2011-2016 file) or DIQ010 = 1 or DIQ050 = 1 or DIQ070 = 1; missing parts count as negative",
                "eGFR equation": "CKD-EPI 2009 with race (version not stated)",
                "DKD": "eGFR < 60 or UACR >= 30 mg/g",
                "domain": "age >= 18, diabetes, RA present (RDW and albumin), UACR and eGFR present; pregnancy not stated, not excluded",
                "age": "continuous (Table 1 mean)",
                "race": "RIDRETH1 5 groups (categories not given; common convention), ref non-Hispanic white",
                "education": "3 groups educ3 (categories not given)",
                "smoking": "never/former/current as defined in Covariates",
                "BMI": "4 groups as in Table 1 (<18.5, 18.5-<25, 25-<30, >=30), ref normal",
                "weighting": "pooled fasting subsample weight: LDL-C, a model term, exists only in the fasting subsample (smallest subsample used)",
                "missing covariates": "paper used MICE; here complete case (fit default)",
            },
            "notes": "b2 independent builder"}

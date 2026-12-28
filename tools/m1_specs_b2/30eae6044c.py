"""M1 second builder (b2), 30eae6044c (ABSI and DKD in diabetes, NHANES 2005-2016; source withheld).
Spec: ABSI x100 per 1 unit, DKD = diabetes + (eGFR 2021 < 60 or ACR >= 30), Model 3, no weights (reading_1).
Sources in fulltext_txt/30eae6044c.txt: population line 12, ABSI 15, outcome and diabetes 18, covariates 21,
statistics and mean imputation 24, Table 1 lines 67-108, Table 2 footnote 132.
"""
import numpy as np

REC_ID = "30eae6044c"
CYCLES = ["2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016"]


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["ABSI_x100"][0](df).replace([np.inf, -np.inf], np.nan)
    e = df.egfr_ckdepi2021
    df["y"] = ((df.uacr >= 30) | (e < 60)).astype(float).where(df.uacr.notna() & e.notna())

    # diabetes: physician diagnosis, insulin or oral agents, OGTT 2-h >= 11.1 mmol/L (200 mg/dL), FPG >= 7.0, HbA1c >= 6.5
    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    df["dm"] = ((df.DIQ010 == 1) | (df.DIQ050 == 1) | (df.DIQ070 == 1) | (ogtt >= 200) | (df.glucose >= 126)
                | (df.hba1c >= 6.5)).astype(float)
    # cancer history MCQ220
    mcq220 = lib.raw(df, s("MCQ"), "MCQ220")
    # smoking: current smokers (SMQ040 1/2) vs never/former
    df["cur_smoke"] = np.where((df.SMQ020 == 1) & df.SMQ040.isin([1, 2]), 1.0,
                               np.where((df.SMQ020 == 2) | ((df.SMQ020 == 1) & (df.SMQ040 == 3)), 0.0, np.nan))
    # drinking: current drinker = at least 12 drinks in any one year (ALQ101 = 1); never drinker otherwise (ALQ101 = 2)
    a101 = lib.raw(df, s("ALQ"), "ALQ101")
    df["drinker"] = (a101 == 1).astype(float).where(a101.isin([1, 2]))
    # PIR categories with an 'unknown' level for missing PIR (Table 1)
    df["pir_cat"] = np.select([df.pir <= 1.3, df.pir <= 3.5, df.pir > 3.5], ["low", "mid", "high"], default="unknown")
    df["pir_cat"] = df.pir_cat.astype(object)
    # hypertension: prior diagnosis or current antihypertensive medication
    b050a = lib.raw(df, s("BPQ"), "BPQ050A")
    df["htn"] = np.where((df.BPQ020 == 1) | (b050a == 1), 1.0, np.where(df.BPQ020 == 2, 0.0, np.nan))

    dom = ((df.age >= 20) & (df.age <= 80) & (mcq220 != 1) & (df.pregnant != 1) & (df.dm == 1)
           & df.uacr.notna() & e.notna() & df.x.notna()
           & df.cur_smoke.notna() & df.drinker.notna() & df.educ3.notna())

    # mean imputation for continuous covariates (stated), on the domain rows
    for c in ["age", "alt", "ast", "tc", "hdl"]:
        df.loc[dom & df[c].isna(), c] = df.loc[dom, c].mean()

    terms = ["x", "female", "age"]
    terms += lib.dummies(df, "race1", "mexican_american")
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += lib.dummies(df, "pir_cat", "low")
    terms += ["cur_smoke", "drinker", "htn", "cvd_history", "alt", "ast", "tc", "hdl"]
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": None,
            "readings": {
                "weight": "no survey weights (reading_1)",
                "ABSI": "WC / (BMI^(2/3) x height^(1/2)) x 100, WC and height in m, BMI from the BMX file (reading_1)",
                "age": "20 to 80 inclusive (80 = top code 80+)",
                "cancer": "MCQ220 = 1 excluded; missing MCQ220 kept",
                "diabetes": "DIQ010 = 1, DIQ050 = 1, DIQ070 = 1, OGTT LBXGLT >= 200 mg/dL, FPG >= 126 mg/dL or "
                            "HbA1c >= 6.5 % (stated definition); borderline not counted",
                "eGFR": "CKD-EPI 2021 creatinine (stated)",
                "DKD": "diabetes and (eGFR < 60 or ACR >= 30); all domain rows are diabetic",
                "smoking": "Methods definition: current smoker (SMQ040 every day/some days) vs never/former "
                           "(Table 1 'Smoking yes' share looks like ever smoking; Methods wording followed)",
                "alcohol": "drinker ALQ101 = 1 (>= 12 drinks in any one year) vs ALQ101 = 2",
                "education": "3 levels (Table 1)",
                "PIR": "categories <= 1.3, > 1.3 to 3.5, > 3.5 plus 'unknown' level for missing (Table 1)",
                "race": "RIDRETH1 5 groups (Table 1)",
                "hypertension": "BPQ020 = 1 or BPQ050A = 1 (stated: diagnosis or medication)",
                "CVD": "heart failure, CHD, angina, MI, stroke (MCQ160B-F)",
                "missing covariates": "mean imputation of continuous covariates (age, ALT, AST, TC, HDL) on the domain as "
                                      "stated; smoking, alcohol, education missing excluded as stated; others complete case",
                "TC, HDL": "total cholesterol file LBXTC, HDL file",
            },
            "notes": "b2 builder, written blind to the first builder"}

"""M1 second builder (b2), 53ca68a923 (CALLY index and CKD, NHANES 1999-2010; source withheld).
Spec: CALLY Q4 vs Q1, CKD = eGFR < 60 and/or UACR >= 30, Model 3 (Table III), survey weighted.
Sources in fulltext_txt/53ca68a923.txt: population line 12, index and CKD line 15, covariates line 21,
statistics line 24, Table I/II categories lines 68-132, Table III footnote line 146.
"""
import numpy as np

REC_ID = "53ca68a923"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010"]


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["cally"] = lib.INDEX["CALLY_gL"][0](df).replace([np.inf, -np.inf], np.nan)
    e = df.egfr_ckdepi2009
    df["y"] = ((df.uacr >= 30) | (e < 60)).astype(float).where(df.uacr.notna() & e.notna())

    # marital status married/unmarried: DMDMARTL 1 = married; 2-6 unmarried; 77/99 missing
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["married"] = (mar == 1).astype(float).where(mar.isin([1, 2, 3, 4, 5, 6]))
    # education: above high school or not (DMDEDUC2 4, 5 vs 1-3)
    df["edu_above_hs"] = df.educ_raw.isin([4, 5]).astype(float).where(df.educ_raw.isin([1, 2, 3, 4, 5]))
    # smoking history: smoker (former or current, i.e. ever 100 cigarettes) vs not; Table I one row 'Smokers'
    df["smoker"] = (df.SMQ020 == 1).astype(float).where(df.SMQ020.isin([1, 2]))

    dom = (df.age >= 20) & (df.pregnant != 1) & df.cally.notna() & e.notna() & df.uacr.notna()
    q, cuts = lib.quantile_dummies(df, "cally", dom, k=4, prefix="cally_q")

    terms = q + ["age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += ["married", "pir", "edu_above_hs", "smoker", "hypertension_any_140", "diabetes_any", "cvd_history",
              "bmi", "tg", "hdl", "ldl", "uric_acid"]
    df["w"] = lib.pooled_weight(df, "fasting")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "cally_q4", "weight": "w",
            "readings": {
                "estimate": "Q4 vs Q1 of CALLY, Model 3 (reading_1)",
                "quartiles": "unweighted quartiles cut on the analytic domain (Table II counts are equal unweighted counts)",
                "CALLY": "albumin g/L x lymphocytes 10^9/L / (CRP mg/L x 10)",
                "age, pregnancy": "age >= 20, RIDEXPRG = 1 excluded",
                "eGFR": "CKD-EPI 2009 with race (version not stated, race named)",
                "CKD": "eGFR < 60 or UACR >= 30",
                "weight": "population weighted design, variable not named; kind fasting (TG and LDL from the fasting "
                          "subsample are Model 3 terms), 4-year weights for 1999-2002 per NCHS rule",
                "race": "RIDRETH1 5 groups",
                "marital status": "married (DMDMARTL = 1) vs unmarried",
                "education": "above high school (DMDEDUC2 4-5) vs not",
                "smoking history": "smoker = ever 100 cigarettes (former or current) vs never",
                "hypertension": "self-report or mean BP >= 140/90 or antihypertensive medication (hypertension_any_140)",
                "diabetes": "self-report, FPG >= 7.0, HbA1c >= 6.5 or insulin/pills (diabetes_any)",
                "CVDs": "CHD, MI, stroke, heart failure, angina (MCQ160B-F)",
                "TG, LDL": "fasting lipid file (LBXTR/LBXTLG, LBDLDL); HDL from HDL file",
                "missing covariates": "not addressed in the paper: complete case",
            },
            "notes": "b2 builder, written blind to the first builder"}

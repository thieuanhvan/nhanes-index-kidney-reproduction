"""M1 second builder (b2), 76d45e5c64 (source withheld).
Spec: UHR x 100, Q4 vs Q1 (fixed cut points 9.27, 12.27, 16.11), DKD = CKD (UACR > 30 and/or eGFR < 60) in diabetes,
Model 3, adults >= 20 with diabetes, NHANES 2001-2018, weighted.
Sources in fulltext_txt/76d45e5c64.txt: population (line 12), exposure/outcome (16), covariates (19-20),
statistics (23), Table 1 (line 30), Table 3 (216-227).
"""
import numpy as np, pandas as pd

REC_ID = "76d45e5c64"
CYCLES = ["2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016",
          "2017-2018"]
# 2017-2018 ALQ142 frequency category -> days per month
CAT_PER_MONTH = {0: 0, 1: 30, 2: 23.8, 3: 15.2, 4: 8.7, 5: 4.3, 6: 2.5, 7: 1, 8: 0.75, 9: 0.375, 10: 0.125}


def _drinking(lib, df):
    """mild / moderate / heavy among past-year drinkers (NHANES convention, Rattan et al.):
    heavy = >= 3 drinks/day (women) or >= 4 (men), or binge (>= 5 drinks on one occasion) on >= 5 days per month;
    moderate = >= 2 drinks/day (women) or >= 3 (men), or binge on >= 2 days per month; mild = other past-year drinkers.
    Non-drinkers in the past year have no category (the paper lists only these three)."""
    s = lib.stems("ALQ")
    new = df.cycle == "2017-2018"
    q = lib.raw(df, s, "ALQ120Q").where(lambda v: v <= 366)
    a121 = lib.raw(df, s, "ALQ121").where(lambda v: v <= 10)
    current = pd.Series(np.where(new, a121 >= 1, q > 0), index=df.index)
    per_day = lib.raw(df, s, "ALQ130").where(lambda v: ~v.isin([77, 99, 777, 999]))
    bq = lib.raw(df, s, ["ALQ140Q", "ALQ141Q"]).where(lambda v: v <= 366)
    bu = lib.raw(df, s, ["ALQ140U", "ALQ141U"])
    binge_old = bq * bu.map({1: 4.33, 2: 1.0, 3: 1 / 12})
    binge_old = binge_old.where(bq != 0, 0.0)
    binge_new = lib.raw(df, s, "ALQ142").map(CAT_PER_MONTH)
    binge = binge_new.where(new, binge_old).fillna(0.0)   # binge item missing: classified on drinks/day
    fem = df.female == 1
    heavy = (per_day >= np.where(fem, 3, 4)) | (binge >= 5)
    moder = (per_day >= np.where(fem, 2, 3)) | (binge >= 2)
    out = np.select([heavy, moder], ["heavy", "moderate"], default="mild").astype(object)
    out = pd.Series(out, index=df.index)
    return out.where(current & per_day.notna(), np.nan)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["uhr"] = lib.INDEX["UHR_x100"][0](df)
    e = df.egfr_ckdepi2009
    df["y"] = ((df.uacr > 30) | (e < 60)).astype(float).where(df.uacr.notna() & e.notna())
    # diabetes: self-report, insulin or oral hypoglycemics, FPG >= 7.0 mmol/L, HbA1c >= 6.5 %, random glucose >= 11.1 mmol/L
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    dpos = ((df.DIQ010 == 1) | (df.DIQ050 == 1) | (pills == 1) | (df.glucose >= 126) | (df.hba1c >= 6.5)
            | (df.glucose_serum >= 200))
    df["dm"] = dpos.astype(float)
    # fixed quartile cut points as written: Q1 < 9.27, Q2 9.27-12.27, Q3 12.27-16.11, Q4 >= 16.11
    g = pd.Series(np.select([df.uhr < 9.27, df.uhr < 12.27, df.uhr < 16.11, df.uhr >= 16.11], [1, 2, 3, 4], default=0),
                  index=df.index).where(df.uhr.notna())
    for j in (2, 3, 4):
        df[f"uhr_q{j}"] = (g == j).astype(float).where(g.notna())
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["coupled"] = np.where(mar.isin([1, 6]), 1.0, np.where(mar.between(2, 5), 0.0, np.nan))
    df["drink"] = _drinking(lib, df)
    import diet_indices_i139 as di
    pa = di.lifestyle(df).pa_total.astype(float)
    df["pa_high"] = (pa >= 500).astype(float).where(pa.notna())
    ins = df.DIQ050; df["antidm"] = np.where((ins == 1) | (pills == 1), 1.0, np.where((ins == 2) & (pills == 2), 0.0, np.nan))
    b100 = lib.raw(df, s("BPQ"), "BPQ100D")
    df["antilipid"] = np.where(b100 == 1, 1.0, np.where(b100 == 2, 0.0, np.nan))
    agedx = lib.raw(df, s("DIQ"), ["DID040", "DID040Q"])
    agedx = agedx.where(agedx != 666, 0.0).where(lambda v: v < 100)
    df["dm_dur"] = (df.age - agedx).clip(lower=0)
    df["bmi3"] = np.select([df.bmi < 25, df.bmi < 30, df.bmi >= 30], ["lt25", "25-30", "ge30"], default="").astype(object)
    df.loc[df.bmi.isna(), "bmi3"] = np.nan
    terms = ["uhr_q2", "uhr_q3", "uhr_q4", "age", "female"]
    terms += lib.dummies(df, "race1", "mexican_american")
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += ["pir", "coupled"]
    terms += lib.dummies(df, "smoking", "never")
    terms += lib.dummies(df, "drink", "mild")
    terms += ["pa_high", "antidm", "antilipid", "dm_dur", "hypertension_any_130", "cvd_history"]
    terms += lib.dummies(df, "bmi3", "lt25")
    terms += ["glucose", "hba1c", "ldl", "wbc", "hgb", "neut_n"]
    df["w"] = lib.pooled_weight(df, "fasting")
    dom = (df.age >= 20) & (df.dm == 1) & df.uhr.notna() & df.uacr.notna() & e.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "uhr_q4", "weight": "w",
            "readings": {
                "estimate": "Model 3 Q4 vs Q1 (spec reading_1)",
                "quartiles": "fixed cut points as written in Methods: < 9.27, 9.27-12.27, 12.27-16.11, >= 16.11 (UHR x 100)",
                "DKD": "UACR > 30 or eGFR (CKD-EPI 2009 with race) < 60 among participants with diabetes",
                "diabetes": "DIQ010 = 1, insulin DIQ050 = 1 or pills DIQ070 (DID070 fallback) = 1, FPG >= 126 mg/dL, "
                            "HbA1c >= 6.5 %, random glucose = serum biochemistry glucose LBXSGL >= 200 mg/dL",
                "age": ">= 20",
                "survey weighting": "weight not named: pooled fasting weight (FPG and LDL are Model 3 terms)",
                "race": "RIDRETH1 5 groups, reference Mexican American (order of the paper's list)",
                "education": "3 levels, reference below high school",
                "PIR": "continuous",
                "marital": "coupled (married, living with partner) vs single/separated (widowed, divorced, separated, never)",
                "smoking": "never / former / current (core SMQ020, SMQ040), reference never",
                "drinking": "mild / moderate / heavy (Rattan convention with binge days) among past-year drinkers; "
                            "non-drinkers have no category (missing), reference mild",
                "physical activity": "total MET-min/week from diet_indices_i139.lifestyle pa_total (GPAQ 2007-2018; "
                                     "1999-2006 leisure PAQIAF + transport); high >= 500",
                "anti-diabetic agents": "insulin DIQ050 or pills = 1 yes; both answered no = 0; else missing",
                "anti-hyperlipidemia agents": "BPQ100D (now taking prescribed cholesterol medicine) as answered; "
                                              "not asked = missing (Table 1: 3536 non-missing, 84.8 % yes)",
                "diabetic duration": "age minus age at diagnosis (DID040 2005+, DID040Q 2001-2004; 666 = < 1 year = 0); "
                                     "undiagnosed = missing",
                "hypertension": "self-report, antihypertensive medication, SBP >= 130 or DBP >= 80 (hypertension_any_130)",
                "CVD": "self-report CHF, CHD, angina, MI, stroke (cvd_history)",
                "BMI": "3 categories < 25, 25-30, >= 30, reference < 25",
                "labs": "FPG, HbA1c, LDL, WBC, hemoglobin, neutrophil count linear"},
            "notes": "b2 independent builder 10/12/2026."}

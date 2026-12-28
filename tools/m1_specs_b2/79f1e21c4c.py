"""M1 second builder (b2), 79f1e21c4c (source withheld).
Spec: TyG continuous per 1 unit, CKD (eGFR CKD-EPI 2009 < 60 or ACR >= 30 mg/g), Model 3, NHANES 1999-2016 plus
2017-March 2020 pre-pandemic (reading_1), weighted (fasting subsample weights, TyG).
Sources (fulltext_txt/79f1e21c4c.txt): population "Study design and population", outcome and CVD, covariates
"Selection of covariates", models "Statistical analysis", codings Table 1.
"""
import numpy as np
import pandas as pd

REC_ID = "79f1e21c4c"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010", "2011-2012",
          "2013-2014", "2015-2016", "2017-2020"]
ALQ121_DAYS = {0: 0.0, 1: 365.0, 2: 286.0, 3: 182.0, 4: 104.0, 5: 52.0, 6: 30.0, 7: 12.0, 8: 9.0, 9: 4.5, 10: 1.5}


def _cat(df, name, conds, labels, known):
    df[name] = np.select(conds, labels, default="").astype(object)
    df.loc[~known, name] = np.nan
    df.loc[df[name] == "", name] = np.nan


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["TyG"][0](df).replace([np.inf, -np.inf], np.nan)
    e = df.egfr_ckdepi2009
    df["y"] = ((df.uacr >= 30) | (e < 60)).astype(float).where(df.uacr.notna() & e.notna())

    # age: Table 1 groups 20-40, 41-60, >60
    _cat(df, "age3", [df.age <= 40, df.age <= 60, df.age > 60], ["a20_40", "a41_60", "a60p"], df.age.notna())
    # BMI: Table 1 normal / overweight / obese (<25, 25-<30, >=30)
    _cat(df, "bmi3", [df.bmi < 25, df.bmi < 30, df.bmi >= 30], ["normal", "over", "obese"], df.bmi.notna())
    # smoking: Table 1 binary, >= 100 cigarettes lifetime (SMQ020)
    df["smk100"] = np.where(df.SMQ020 == 1, 1.0, np.where(df.SMQ020 == 2, 0.0, np.nan))
    # alcohol: number of days of alcohol consumption in the past year
    a100 = lib.raw(df, s("ALQ"), ["ALQ100", "ALD100", "ALQ101"])
    a110 = lib.raw(df, s("ALQ"), "ALQ110")
    q = lib.raw(df, s("ALQ"), "ALQ120Q")
    u = lib.raw(df, s("ALQ"), "ALQ120U")
    q = q.where(q <= 365)
    mult = u.map({1: 52.0, 2: 12.0, 3: 1.0})
    days_old = np.where(q == 0, 0.0, q * mult)
    days_old = pd.Series(days_old, index=df.index)
    days_old[(a100 == 2) & (a110 == 2)] = 0.0
    a111 = lib.raw(df, s("ALQ"), "ALQ111")
    a121 = lib.raw(df, s("ALQ"), "ALQ121")
    days_new = a121.map(ALQ121_DAYS)
    days_new[a111 == 2] = 0.0
    df["alc_days"] = np.where(df.cycle == "2017-2020", days_new, days_old)
    # hypertension: told hypertension, mean SBP > 130 or DBP > 80 ("exceeding"), taking prescription
    pos = (df.BPQ020 == 1) | (df.sbp > 130) | (df.dbp > 80) | (df.BPQ_med_now == 1)
    obs = df.BPQ020.isin([1, 2]) | (df.sbp.notna() & df.dbp.notna())
    df["htn"] = np.where(pos, 1.0, np.where(obs, 0.0, np.nan))
    # diabetes: self-report, insulin or other diabetes treatment, HbA1c > 6.5 %, FPG >= 7.0 mmol/L
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = (df.DIQ010 == 1) | (df.DIQ050 == 1) | (pills == 1) | (df.hba1c > 6.5) | (df.glucose >= 126)
    obs = df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose.notna()
    df["dm"] = np.where(pos, 1.0, np.where(obs, 0.0, np.nan))

    terms = ["x", "female"]
    terms += lib.dummies(df, "age3", "a20_40")
    terms += lib.dummies(df, "race1", "nh_white")
    terms += lib.dummies(df, "bmi3", "normal")
    terms += ["waist"]
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += ["smk100", "alc_days", "sbp", "dbp", "ast", "alt", "uric_acid", "tc", "ldl", "hdl", "calcium", "htn", "dm"]
    df["w"] = lib.pooled_weight(df, "fasting")
    cancer = lib.raw(df, s("MCQ"), "MCQ220")
    dom = (df.age >= 20) & (cancer != 1) & (df.pregnant != 1) & df.uacr.notna() & e.notna() & df.x.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "cycles": "1999-2000 to 2015-2016 plus 2017-March 2020 pre-pandemic file (reading_1)",
                "eGFR equation": "CKD-EPI 2009 with race (reading_1)",
                "CKD": "eGFR < 60 or ACR >= 30 mg/g",
                "domain": "age >= 20, MCQ220 = 1 (ever told cancer) excluded, RIDEXPRG = 1 excluded, ACR, eGFR and TyG present",
                "age coding": "3 groups as in Table 1 (20-40, 41-60, >60), ref 20-40; methods give no coding",
                "BMI coding": "3 groups as in Table 1 (<25, 25-<30, >=30), ref normal",
                "WC, SBP, DBP, AST, ALT, uric acid, TC, LDL-C, HDL-C, calcium": "continuous in NHANES units (mg/dL, U/L, mmHg, cm)",
                "smoking": "binary >= 100 cigarettes lifetime (SMQ020) as in Table 1",
                "education": "3 groups (less than high school, high school/GED, above); Table 1 'Others' (DMDEDUC2 7/9) stays missing",
                "race": "RIDRETH1 5 groups, ref non-Hispanic white",
                "alcohol": "days drinking in past year, continuous: 1999-2016 ALQ120Q x unit (week 52, month 12, year 1), 0 for lifetime <12 drinks; 2017-2020 ALQ121 category midpoints (days/year), 0 for never drank (ALQ111 = 2)",
                "hypertension": "BPQ020 = 1 or mean SBP > 130 or mean DBP > 80 ('exceeding', strict) or currently taking prescription (BPQ050A)",
                "diabetes": "DIQ010 = 1 or insulin (DIQ050) or pills (DIQ070/DID070) or HbA1c > 6.5 (strict, as written) or FPG >= 126 mg/dL",
                "weighting": "pooled fasting subsample weight (TyG uses fasting glucose and TG)",
                "missing covariates": "paper used mode/median imputation; here complete case (fit default)",
            },
            "notes": "b2 independent builder. Table 1 alcohol mean 4.29 days suggests the raw ALQ120Q number may have been used; literal days/year kept."}

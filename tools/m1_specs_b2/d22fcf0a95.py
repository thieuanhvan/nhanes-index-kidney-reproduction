"""M1 second builder (b2), d22fcf0a95 (source withheld).
Spec: NPAR quartiles, Q2 vs Q1 (reading_1), CKD (eGFR < 60 CKD-EPI or UACR >= 30 mg/g), Model3, NHANES 2009-2018,
unweighted (no weight variable reported).
Sources (fulltext_txt/d22fcf0a95.txt): population 2.1, exposure 2.2, outcome 2.3, covariates 2.4, models 2.5, Table 1.
"""
import numpy as np
import pandas as pd

REC_ID = "d22fcf0a95"
CYCLES = ["2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]
ALQ121_DAYS = {0: 0.0, 1: 365.0, 2: 286.0, 3: 182.0, 4: 104.0, 5: 52.0, 6: 30.0, 7: 12.0, 8: 9.0, 9: 4.5, 10: 1.5}


def _cat(df, name, conds, labels, known):
    df[name] = np.select(conds, labels, default="").astype(object)
    df.loc[~known, name] = np.nan
    df.loc[df[name] == "", name] = np.nan


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["npar"] = lib.INDEX["NPAR"][0](df).replace([np.inf, -np.inf], np.nan)
    e = df.egfr_ckdepi2009
    df["y"] = ((df.uacr >= 30) | (e < 60)).astype(float).where(df.uacr.notna() & e.notna())

    # marital status: 6 categories (DMDMARTL 1 married, 2 widowed, 3 divorced, 4 separated, 5 never married, 6 partner)
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["marital"] = mar.map({1: "married", 2: "widowed", 3: "divorced", 4: "separated", 5: "never", 6: "partner"})
    # PIR: low (<1.5), medium (1.5-3.5), high (>3.5)
    _cat(df, "pir3", [df.pir < 1.5, df.pir <= 3.5, df.pir > 3.5], ["low", "mid", "high"], df.pir.notna())
    # alcohol: never (<12 drinks lifetime), low-to-moderate (<=1/day women, <=2/day men, average over past year), severe
    a101 = lib.raw(df, s("ALQ"), "ALQ101")
    a110 = lib.raw(df, s("ALQ"), "ALQ110")
    q = lib.raw(df, s("ALQ"), "ALQ120Q")
    u = lib.raw(df, s("ALQ"), "ALQ120U")
    q = q.where(q <= 365)
    days_old = pd.Series(np.where(q == 0, 0.0, q * u.map({1: 52.0, 2: 12.0, 3: 1.0})), index=df.index)
    never_old = (a101 == 2) & (a110 == 2)
    a111 = lib.raw(df, s("ALQ"), "ALQ111")
    a121 = lib.raw(df, s("ALQ"), "ALQ121")
    days_new = a121.map(ALQ121_DAYS)
    never_new = a111 == 2
    new = df.cycle == "2017-2018"
    days = pd.Series(np.where(new, days_new, days_old), index=df.index)
    never = pd.Series(np.where(new, never_new, never_old), index=df.index).astype(bool)
    a130 = lib.raw(df, s("ALQ"), "ALQ130")
    a130 = a130.where(a130 < 77)
    per_day = pd.Series(np.where(days == 0, 0.0, days * a130 / 365.0), index=df.index)
    lim = np.where(df.female == 1, 1.0, 2.0)
    _cat(df, "alc", [never, per_day <= lim, per_day > lim], ["never", "lowmod", "severe"], never | per_day.notna())
    # HBP: SBP >= 130 or DBP >= 90 (as written), physician diagnosis, antihypertensive medication
    pos = (df.sbp >= 130) | (df.dbp >= 90) | (df.BPQ020 == 1) | (df.BPQ_med_now == 1)
    obs = df.BPQ020.isin([1, 2]) | (df.sbp.notna() & df.dbp.notna())
    df["hbp"] = np.where(pos, 1.0, np.where(obs, 0.0, np.nan))
    # DM: diagnosis, antidiabetic medication or insulin, FPG >= 7.0, OGTT 2-h >= 11.1 mmol/L, HbA1c >= 6.5
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    pos = (df.DIQ010 == 1) | (df.DIQ050 == 1) | (pills == 1) | (df.glucose >= 126) | (ogtt >= 200) | (df.hba1c >= 6.5)
    obs = df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose.notna()
    df["dm"] = np.where(pos, 1.0, np.where(obs, 0.0, np.nan))
    # CVD: congestive heart failure, coronary heart disease, angina, heart attack (no stroke)
    cv = df[["MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E"]]
    df["cvd"] = np.where((cv == 1).any(axis=1), 1.0, np.where(cv.isin([1, 2]).all(axis=1), 0.0, np.nan))

    dom = (df.age >= 20) & (df.pregnant != 1) & df.scr.notna() & df.uacr.notna() & df.npar.notna()
    qn, cuts = lib.quantile_dummies(df, "npar", dom, k=4, prefix="x_q")
    terms = qn + ["age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += lib.dummies(df, "marital", "married")
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += lib.dummies(df, "pir3", "low")
    terms += lib.dummies(df, "alc", "never")
    terms += lib.dummies(df, "smoking", "never")
    terms += ["bmi", "hbp", "dm", "cvd"]
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x_q2", "weight": None,
            "readings": {
                "estimate": "Model3 Q2 vs Q1 (reading_1)",
                "quartiles": "unweighted quartiles of NPAR cut on the domain rows",
                "NPAR": "neutrophil % / albumin g/dL",
                "eGFR equation": "CKD-EPI 2009 with race (version not stated)",
                "CKD": "eGFR < 60 or UACR >= 30 mg/g",
                "domain": "age >= 20, RIDEXPRG = 1 excluded, Scr and UACR both present, NPAR present",
                "age, BMI": "continuous (Table 1 reports mean)",
                "race": "RIDRETH1 5 groups, ref non-Hispanic white",
                "marital status": "6 categories DMDMARTL 1-6, ref married",
                "education": "3 groups (less than high school, high school, more than high school)",
                "PIR": "3 groups <1.5, 1.5-3.5 (3.5 in medium), >3.5",
                "alcohol": "never = <12 drinks lifetime (ALQ101 = 2 and ALQ110 = 2; 2017-2018 ALQ111 = 2 never had a drink); otherwise average drinks/day over past year = days/year (ALQ120Q x unit, or ALQ121 category midpoint) x ALQ130 / 365; low-to-moderate <=1 women, <=2 men (former drinkers with 0 days fall here), severe above",
                "smoking": "never/former/current (SMQ020, SMQ040)",
                "HBP": "SBP >= 130 or DBP >= 90 as written, BPQ020 = 1, BPQ050A = 1",
                "DM": "DIQ010 = 1, DIQ050 = 1, DIQ070/DID070 = 1, FPG >= 126, OGTT >= 200 (2009-2016 file), HbA1c >= 6.5",
                "CVD": "MCQ160B/C/D/E (CHF, CHD, angina, heart attack), stroke not included as written",
                "weighting": "unweighted (no weight variable reported)",
                "missing covariates": "paper used random-forest MICE; here complete case (fit default)",
            },
            "notes": "b2 independent builder; quartile cuts " + ", ".join(str(int(c * 10000) / 10000) for c in cuts)}

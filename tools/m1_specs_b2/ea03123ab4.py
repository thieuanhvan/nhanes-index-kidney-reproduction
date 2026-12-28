"""M1 second builder (b2), ea03123ab4 (source withheld). METS-VF and albuminuria.
Spec: METS-VF continuous per 1 unit (printed coefficient 3.239), UACR >= 30 mg/g, Model 3, NHANES 1999-2018, age >= 20.
"""
import numpy as np
import pandas as pd

REC_ID = "ea03123ab4"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010",
          "2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["METS-VF_3.239"][0](df).replace([np.inf, -np.inf], np.nan)
    df["y"] = (df.uacr >= 30).astype(float).where(df.uacr.notna())

    df["age60"] = (df.age >= 60).astype(float).where(df.age.notna())
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["married"] = _flag(df, mar == 1, mar.isin([1, 2, 3, 4, 5, 6]))
    df["eversmk"] = _flag(df, df.SMQ020 == 1, df.SMQ020.isin([1, 2]))
    df["htn_cov"] = df["hypertension_any_140"]
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = (df.glucose >= 126) | (df.hba1c >= 6.5) | (df.DIQ010 == 1) | (df.DIQ050 == 1) | (pills == 1)
    df["dm_cov"] = _flag(df, pos, df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose.notna())
    b = df.bmi
    df["bmig"] = pd.Series(np.select([b < 25, b < 30, b >= 30], ["b1_lt25", "b2_25_30", "b3_ge30"], default=""),
                           index=df.index).replace("", np.nan).astype(object)

    terms = ["x", "age60", "female"] + lib.dummies(df, "race1", "nh_white") + ["married", "pir"]
    terms += lib.dummies(df, "educ3", "lt_hs") + ["eversmk", "htn_cov", "dm_cov", "cvd_history"]
    terms += lib.dummies(df, "bmig", "b1_lt25") + ["tc", "ldl", "egfr_ckdepi2009"]
    dom = (df.age >= 20) & df.x.notna() & df.uacr.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": None,
            "readings": {
                "survey weights in regression": "unweighted; weights stated only for descriptive statistics (reading_1)",
                "index": "printed formula with coefficient 3.239 (lib.INDEX 'METS-VF_3.239'), base variables (reading_1), per 1 unit",
                "albuminuria": "UACR >= 30 mg/g",
                "age": "group < 60 / >= 60 as the model footnote",
                "marital status": "married (DMDMARTL = 1) vs all others, as the Table 1 row 'Married' (56.78 percent weighted); living with partner counted as not married",
                "PIR, TC, LDL, eGFR": "continuous (Table 1 medians)",
                "education": "3 levels", "smoking history": "ever vs never (SMQ020), 'current and former smokers'",
                "hypertension": "SBP >= 140, DBP >= 90, self-report or medication",
                "diabetes": "FPG >= 126, HbA1c >= 6.5, self-report, pills or insulin",
                "CVD": "MCQ160B-F any yes; 0 needs all five answered",
                "eGFR equation": "CKD-EPI 2009 with race (version not stated)",
                "missing covariates": "the paper imputes covariates with a random forest algorithm; this is not one of the simple single imputations the brief applies (median, mean, mode, missing category), so complete case is used",
                "pregnancy": "not excluded (not stated)"},
            "notes": "second independent builder (b2), written before first execution; random forest imputation not reproduced, so n is expected below the paper's 22514"}

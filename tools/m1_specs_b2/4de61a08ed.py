"""M1 second builder (b2), 4de61a08ed (source withheld). HRR and albuminuria.
Spec: two-segment logistic model, knot 1.213, OR per 0.1 unit below the knot, UACR > 30 mg/g, NHANES 2007-2018, Table 3 covariates.
Sources in fulltext_txt/4de61a08ed.txt: sections Study population, Exposure variables and outcome definition, Covariates, Statistical analysis; Tables 1 to 3 (lines 126-227).
"""
import numpy as np
import pandas as pd

REC_ID = "4de61a08ed"
CYCLES = ["2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]
KNOT = 1.213
# ALQ121 (2017-2018): days per year at the middle of each answer
DAYS = {0: 0, 1: 365, 2: 300, 3: 182, 4: 104, 5: 52, 6: 30, 7: 12, 8: 9, 9: 4.5, 10: 1.5}


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["hrr"] = lib.INDEX["HRR"][0](df).round(2)
    df["x_lo"] = np.minimum(df.hrr - KNOT, 0) / 0.1
    df["x_hi"] = np.maximum(df.hrr - KNOT, 0) / 0.1
    df["y"] = (df.uacr > 30).astype(float).where(df.uacr.notna())

    df["smoker"] = _flag(df, df.SMQ020 == 1, df.SMQ020.isin([1, 2]))
    a = s("ALQ")
    a101 = lib.raw(df, a, "ALQ101")
    drink = _flag(df, a101 == 1, a101 == 2)
    a111, a121, a130 = lib.raw(df, a, "ALQ111"), lib.raw(df, a, "ALQ121"), lib.raw(df, a, "ALQ130")
    days = a121.round().map(DAYS)
    vol = days * a130.where(a130 < 777)
    drink_j = _flag(df, (vol >= 12) | (days >= 12), (a111 == 2) | (days == 0) | vol.notna())
    df["drinker"] = drink.where(df.cycle != "2017-2018", drink_j)
    df["htn_cov"] = df["hypertension_any_140"]
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = (df.DIQ010 == 1) | (df.DIQ050 == 1) | (pills == 1) | (df.glucose >= 126) | (df.hba1c >= 6.5)
    df["dm_cov"] = _flag(df, pos, df.DIQ010.isin([1, 2, 3]) | df.glucose.notna() | df.hba1c.notna())

    terms = ["x_lo", "x_hi", "female", "age", "bmi", "pir", "tc", "tg_serum", "alt", "ast", "bun", "uric_acid", "scr", "egfr_ckdepi2009"]
    terms += lib.dummies(df, "race1", "mexican_american")
    terms += ["smoker", "drinker", "htn_cov", "dm_cov", "cvd_history"]
    terms += lib.dummies(df, "educ3", "lt_hs")

    dom = (df.age >= 20) & df.uacr.notna() & df.hrr.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x_lo", "weight": None,
            "readings": {
                "which segment": "HRR < 1.213, per 0.1 unit (reading_1)",
                "covariate set": "Table 3 footnote, 19 variables (reading_1)",
                "piecewise form": "one model with two slopes meeting at the knot 1.213 (both segments in the same model)",
                "HRR rounding": "rounded to two decimals, as the paper states",
                "weights": "none; the paper reports no weighting and Table 1 percentages are unweighted",
                "eGFR equation": "CKD-EPI 2009 with race (version not stated)",
                "triglycerides": "serum biochemistry TG (LBXSTR), same panel as ALT, AST, BUN, UA and Cr: the paper mentions no fasting subsample and shows TG for all 13971; the Table 1 median of 121 mg/dL fits non-fasting values",
                "total cholesterol": "LBXTC, mg/dL (unit does not affect the target)",
                "continuous covariates": "age, BMI, PIR and laboratory values continuous as in Table 1",
                "smoking": "SMQ020 yes/no",
                "drinking": "12 or more drinks in a year: ALQ101 in 2007-2016; 2017-2018 from ALQ121 (days per year, middle of each answer) x ALQ130 >= 12, or 12 or more drinking days",
                "hypertension": "BPQ020, BPQ050A, mean SBP >= 140 or DBP >= 90",
                "diabetes": "DIQ010, insulin, oral drugs (DIQ070, DID070 in 2007-2008), FPG >= 126, HbA1c >= 6.5",
                "CVD": "any of MCQ160B-F; 0 needs all five answered",
                "education and race": "3 levels; RIDRETH1 5 groups"},
            "notes": "second independent builder (b2), written before first execution; the paper reanalysed after multiple imputation of covariates, which is not applied here (complete cases)"}

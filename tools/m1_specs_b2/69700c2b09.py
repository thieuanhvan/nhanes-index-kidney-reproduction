"""M1 second builder (b2), 69700c2b09 (source withheld). NHHR and DKD.
Spec: NHHR continuous per 1 unit, DKD = UACR >= 30 or eGFR < 60 among people with diabetes, single adjusted model, WTDR2D / 6.
Sources in fulltext_txt/69700c2b09.txt: population line 13, DKD line 19, covariates line 22, weights line 25, Table 1 lines 122-174, Table 2 line 176.
"""
import numpy as np
import pandas as pd

REC_ID = "69700c2b09"
CYCLES = ["2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def _cat(df, conds, labels):
    return pd.Series(np.select(conds, labels, default=""), index=df.index).replace("", np.nan).astype(object)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["NHHR"][0](df)
    df["y"] = ((df.uacr >= 30) | (df.egfr_ckdepi2009 < 60)).astype(float).where(df.uacr.notna() & df.egfr_ckdepi2009.notna())

    # diabetes: self-report, insulin or oral drugs (DIQ070; DID070 in 2005-2008), FPG >= 126, HbA1c >= 6.5
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    dm = (df.DIQ010 == 1) | (df.DIQ050 == 1) | (pills == 1) | (df.glucose >= 126) | (df.hba1c >= 6.5)

    ed3 = lib.raw(df, s("DEMO"), "DMDEDUC3")
    ed_y = _cat(df, [ed3.isin(list(range(0, 13)) + [55, 66]), ed3.isin([13, 14]), ed3 == 15], ["lt_hs", "hs_ged", "gt_hs"])
    df["educ"] = df.educ3.where(df.age >= 20, ed_y).astype(object)
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["married"] = _flag(df, mar.isin([1, 6]), mar.isin([1, 2, 3, 4, 5, 6]))
    df["pir_c"] = _cat(df, [df.pir <= 1, (df.pir > 1) & (df.pir <= 3), df.pir > 3], ["1_le1", "2_1to3", "3_gt3"])
    df["bmi_c"] = _cat(df, [df.bmi < 25, (df.bmi >= 25) & (df.bmi < 30), df.bmi >= 30], ["1_lt25", "2_25to30", "3_ge30"])
    df["smoker"] = _flag(df, df.SMQ020 == 1, df.SMQ020.isin([1, 2]))
    a101 = lib.raw(df, s("ALQ"), "ALQ101")
    df["alcohol"] = pd.Series(np.select([a101 == 1, a101 == 2], ["yes", "no"], default="missing"), index=df.index).astype(object)
    df["htn_cov"] = _flag(df, (df.BPQ020 == 1) | (df.sbp > 140) | (df.dbp > 90), df.BPQ020.isin([1, 2]) | (df.sbp.notna() & df.dbp.notna()))
    ua = df.uric_acid * 59.48
    df["hyperuric"] = _flag(df, ((df.female == 0) & (ua > 420)) | ((df.female == 1) & (ua > 360)), ua.notna())
    p = s("PAQ")
    df["active"] = ((lib.raw(df, p, "PAQ650") == 1) | (lib.raw(df, p, "PAD200") == 1)).astype(float)
    c1, c2 = lib.raw(df, s("DR1TOT"), "DR1TCHOL"), lib.raw(df, s("DR2TOT"), "DR2TCHOL")
    df["diet_chol"] = (c1 + c2) / 2

    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "race1", "mexican_american")
    terms += ["married"]
    terms += lib.dummies(df, "educ", "lt_hs")
    terms += lib.dummies(df, "pir_c", "1_le1")
    terms += lib.dummies(df, "bmi_c", "1_lt25")
    terms += ["smoker"]
    terms += lib.dummies(df, "alcohol", "no")
    terms += ["htn_cov", "hyperuric", "active", "diet_chol", "ast", "alt"]

    w = lib.raw(df, s("DR1TOT"), "WTDR2D")
    df["w"] = w / 6
    dom = (df.age >= 18) & dm & (df.pregnant != 1) & df.x.notna() & df.y.notna() & (w > 0)
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "which weight": "WTDR2D / 6 (reading_1)",
                "exposure scale": "NHHR continuous, OR per 1 unit",
                "eGFR equation": "CKD-EPI 2009 with race (equation not stated)",
                "diabetes": "DIQ010 = 1, insulin (DIQ050), oral drugs (DIQ070, DID070 in 2005-2008), FPG >= 126 mg/dL or HbA1c >= 6.5",
                "missing weighted data": "WTDR2D missing or zero excluded",
                "age": "continuous (Table 1 median)",
                "PIR and BMI": "categories of Table 1, the only form shown: PIR <=1, >1 to 3, >3; BMI <25, 25 to <30, >=30",
                "education": "3 levels; age 18-19 mapped from DMDEDUC3; the 0.03 % do not know stays missing",
                "marital status": "married or living with partner vs other; the 0.07 % refused stays missing",
                "smoking": "SMQ020 yes/no; the 0.05 % refused or do not know stays missing",
                "alcohol": "ALQ101 (12 or more drinks in any one year) yes / no / missing or do not know, the third category kept as in Table 1",
                "hypertension": "BPQ020 = 1 or mean SBP > 140 or DBP > 90 (exceeding 140/90), medication not listed by the paper",
                "hyperuricemia": "uric acid > 420 umol/L men, > 360 umol/L women (mg/dL x 59.48; the text prints mmol/L)",
                "physical activity": "active = vigorous recreational activity (PAQ650 = 1 in 2007-2016, PAD200 = 1 in 2005-2006); all other cases inactive, as written",
                "dietary cholesterol": "mean of day 1 and day 2, both days needed; continuous in mg"},
            "notes": "second independent builder (b2), written before first execution; no imputation stated by the paper"}

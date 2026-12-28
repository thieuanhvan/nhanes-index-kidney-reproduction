"""M1 second builder (b2), cef539b61e (source withheld). SII/1000 and CKD.
Spec: SII/1000 continuous, CKD (eGFR < 60 or UACR >= 30), Model 3, NHANES 2007-2018, subsample weight.
"""
import numpy as np
import pandas as pd

REC_ID = "cef539b61e"
CYCLES = ["2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def _cat(df, conds, names):
    return pd.Series(np.select(conds, names, default=""), index=df.index).replace("", np.nan).astype(object)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["SII"][0](df).replace([np.inf, -np.inf], np.nan) / 1000
    df["y"] = df["ckd_2009"]

    # education, 18-19 years from DMDEDUC3
    ed3 = lib.raw(df, s("DEMO"), "DMDEDUC3")
    ed_y = _cat(df, [ed3.isin(list(range(0, 13)) + [55, 66]), ed3.isin([13, 14]), ed3 == 15], ["lt_hs", "hs_ged", "gt_hs"])
    df["educ"] = df.educ3.where(df.age >= 20, ed_y).astype(object)

    # alcohol: never / former / mild / moderate / heavy
    a = s("ALQ")
    y12, life12 = lib.raw(df, a, "ALQ101"), lib.raw(df, a, "ALQ110")
    freq = lib.raw(df, a, "ALQ120Q")
    freq = freq.where(~freq.isin([777, 999]))
    a111, a121 = lib.raw(df, a, "ALQ111"), lib.raw(df, a, "ALQ121")
    a121 = a121.where(~a121.isin([77, 99]))
    dpd = lib.raw(df, a, "ALQ130")
    dpd = dpd.where(~dpd.isin([777, 999]))
    bq = lib.raw(df, a, ["ALQ141Q", "ALQ140Q"])
    bq = bq.where(~bq.isin([777, 999, 7777, 9999]))
    bu = lib.raw(df, a, ["ALQ141U", "ALQ140U"])
    binge = pd.Series(np.select([bq == 0, bu == 1, bu == 2, bu == 3], [0.0, bq * 52 / 12, bq, bq / 12], default=np.nan), index=df.index)
    b142 = lib.raw(df, a, "ALQ142").map({0: 0, 1: 30, 2: 25, 3: 15, 4: 8.6, 5: 4.3, 6: 2.5, 7: 1, 8: 0.75, 9: 0.4, 10: 0.1})
    binge = binge.fillna(b142)
    never = ((y12 == 2) & (life12 == 2)) | (a111 == 2)
    current = (freq >= 1) | (a121 >= 1)
    former = (((y12 == 1) | (life12 == 1)) & (freq == 0)) | ((a111 == 1) & (a121 == 0))
    fem = df.female == 1
    heavy = current & ((dpd >= np.where(fem, 3, 4)) | (binge >= 5))
    moder = current & ((dpd >= np.where(fem, 2, 3)) | (binge >= 2))
    df["alcohol"] = _cat(df, [never, former, heavy, moder, current & dpd.notna()], ["never", "former", "heavy", "moderate", "mild"])

    # diabetes: no / pre-diabetes / diabetes
    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    oral = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    dm = (df.DIQ010 == 1) | (df.DIQ050 == 1) | (oral == 1) | (df.hba1c >= 6.5) | (df.glucose >= 126) | (ogtt >= 200)
    pre = (df.glucose >= 110) | (ogtt >= 140)
    df["dm3"] = _cat(df, [dm, pre, df.DIQ010.notna() & df.glucose.notna()], ["dm", "pre", "no"])
    # hyperlipidemia: NCEP cut points or lipid-lowering drug
    drug = lib.raw(df, s("BPQ"), "BPQ100D") == 1
    pos = (df.tg >= 150) | (df.tc >= 200) | (df.ldl >= 130) | (df.hdl < np.where(fem, 50, 40)) | drug
    df["hyperlip"] = _flag(df, pos, df.tg.notna() & df.tc.notna() & df.hdl.notna())

    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += lib.dummies(df, "educ", "lt_hs")
    terms += lib.dummies(df, "alcohol", "never")
    terms += lib.dummies(df, "smoking", "never")
    terms += ["pir", "bmi", "waist", "dbp", "sbp", "glucose", "alt", "ast", "scr", "uric_acid", "tg", "tc", "hdl", "ldl",
              "egfr_ckdepi2009", "hyperlip", "hypertension_any_140"]
    terms += lib.dummies(df, "dm3", "no")

    df["w"] = lib.pooled_weight(df, "fasting")
    dom = (df.age >= 18) & (df.pregnant != 1) & df.x.notna() & df.uacr.notna() & df.egfr_ckdepi2009.notna() & (df.w > 0)
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "weight variable": "subsample weight (reading_1): fasting weight WTSAF2YR / 6, as TG and LDL-C are covariates",
                "eGFR equation": "CKD-EPI, version not stated (reading_1); 2009 with race by the brief's rule 5",
                "exposure scale": "SII / 1000, per 1 unit",
                "blood glucose": "fasting plasma glucose (LBXGLU)",
                "alcohol": "5 levels of Table 1, cut points not stated; common NHANES rule: never < 12 lifetime drinks; former none in past 12 months; heavy >= 3 (women) or >= 4 (men) drinks/day or >= 5 binge days/month; moderate >= 2 / >= 3 or >= 2 binge days/month; mild otherwise. 2017-2018 from ALQ111, ALQ121, ALQ142",
                "diabetes": "3 levels of Table 1, cut points not stated; DM = diagnosis, insulin or oral drug, HbA1c >= 6.5, FPG >= 126 or OGTT >= 200 mg/dL; pre-DM = FPG 110-125 or OGTT 140-199 (WHO), in line with the 17.58 % share in Table 1",
                "hypertension": "not defined in the text; SBP >= 140 or DBP >= 90, self-report or medication",
                "hyperlipidemia": "not defined in the text; TG >= 150, TC >= 200, LDL >= 130, HDL < 40 men / < 50 women, or lipid-lowering drug (BPQ100D)",
                "education": "3 levels; age 18-19 mapped from DMDEDUC3",
                "race": "RIDRETH1 5 groups",
                "Cr and eGFR": "both entered in Model 3 as the paper lists them"},
            "notes": "second independent builder (b2), written before first execution"}

"""M1 second builder (b2), 8991f10763 (source withheld). AISI and CKD.
Spec: AISI/100 continuous, CKD = eGFR < 60 or ACR >= 30 mg/g, Model 3 (Table 2 footnote), NHANES 2007-2018, age >= 20.
"""
import numpy as np
import pandas as pd

REC_ID = "8991f10763"
CYCLES = ["2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def _cut(df, v, conds, names):
    return pd.Series(np.select(conds, names, default=""), index=df.index).replace("", np.nan).where(v.notna()).astype(object)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = (lib.INDEX["AISI"][0](df) / 100).replace([np.inf, -np.inf], np.nan)
    e = df.egfr_ckdepi2009
    df["y"] = ((e < 60) | (df.uacr >= 30)).astype(float).where(e.notna() & df.uacr.notna())

    df["ageg"] = _cut(df, df.age, [df.age < 40, df.age < 60, df.age >= 60], ["a20_39", "a40_59", "a60"])
    df["pirg"] = _cut(df, df.pir, [df.pir < 1.3, df.pir <= 3.5, df.pir > 3.5], ["p1_low", "p2_mid", "p3_high"])
    df["bmig"] = _cut(df, df.bmi, [df.bmi < 25, df.bmi <= 30, df.bmi > 30], ["b1_lt25", "b2_25_30", "b3_gt30"])
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["coupled"] = _flag(df, mar.isin([1, 6]), mar.isin([1, 2, 3, 4, 5, 6]))
    df["eversmk"] = _flag(df, df.SMQ020 == 1, df.SMQ020.isin([1, 2]))

    # drinking: at least 12 drinks in a year. 2007-2016 ALQ101; 2017-2018 frequency (ALQ121) x drinks per day (ALQ130)
    a = s("ALQ")
    q101 = lib.raw(df, a, "ALQ101")
    q111, q121, q130 = lib.raw(df, a, "ALQ111"), lib.raw(df, a, "ALQ121"), lib.raw(df, a, "ALQ130")
    days = q121.map({0: 0, 1: 365, 2: 300, 3: 182, 4: 104, 5: 52, 6: 30, 7: 12, 8: 9, 9: 4.5, 10: 1.5})
    vol = (days * q130.where(q130 < 100)).where(days != 0, 0.0)
    is_j = df.cycle == "2017-2018"
    drink_j = _flag(df, vol >= 12, (q111 == 2) | vol.notna())
    df["drink"] = _flag(df, q101 == 1, q101.isin([1, 2])).where(~is_j, drink_j)

    ua = df.uric_acid
    df["hyperuric"] = _flag(df, ((df.female == 0) & (ua > 7.0)) | ((df.female == 1) & (ua > 5.7)), ua.notna())
    pos = (df.sbp >= 140) | (df.dbp >= 90) | ((df.BPQ020 == 1) & (df.BPQ_med_now == 1))
    df["htn_cov"] = _flag(df, pos, df.BPQ020.isin([1, 2]) | (df.sbp.notna() & df.dbp.notna()))
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = (df.hba1c > 6.5) | (df.glucose >= 126) | (df.DIQ010 == 1) | (df.DIQ050 == 1) | (pills == 1)
    df["dm_cov"] = _flag(df, pos, df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose.notna())

    terms = ["x"] + lib.dummies(df, "ageg", "a20_39") + ["female"] + lib.dummies(df, "race1", "nh_white") + ["coupled"]
    terms += lib.dummies(df, "educ3", "lt_hs") + lib.dummies(df, "pirg", "p1_low") + lib.dummies(df, "bmig", "b1_lt25")
    terms += ["alt", "ast", "tc", "tg_serum", "drink", "eversmk", "htn_cov", "hyperuric", "dm_cov"]
    df["w"] = lib.pooled_weight(df, "mec")
    dom = (df.age >= 20) & df.x.notna() & df.y.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "covariate set": "Table 2 footnote: hyperuricemia, no blood uric acid (reading_1)",
                "exposure scale": "AISI/100, per 1 unit",
                "outcome": "eGFR < 60 (CKD-EPI 2009 with race, version not stated) or ACR >= 30; both measures required ('complete CKD data')",
                "age, PIR, BMI": "entered as the categories of Methods 2.5 (20-39/40-59/60+; <1.3/1.3-3.5/>3.5; <25/25-30/>30)",
                "triglycerides": "biochemistry-panel TG (LBXSTR), because TG is a covariate of the whole examined sample and no fasting subsample is mentioned",
                "education": "text categories: below HS, HS/GED, above HS (DMDEDUC2 1-2 / 3 / 4-5); Table 1 count of 2271 below HS looks like grade < 9 only, text followed",
                "marital status": "coupled = married or living with partner (DMDMARTL 1, 6)",
                "drinking": "ALQ101 (at least 12 drinks in a year) 2007-2016; 2017-2018 ALQ121 frequency midpoint x ALQ130 >= 12 per year, never drinkers (ALQ111 = 2) no",
                "smoking": "SMQ020 yes/no (100 cigarettes)",
                "hypertension": "mean SBP >= 140 or DBP >= 90 or (self-report AND current antihypertensive drug), literal 'self-report along with the use'",
                "diabetes": "HbA1c > 6.5 ('exceeding'), fasting glucose >= 126, diagnosis, pills or insulin; borderline = no",
                "hyperuricemia": "> 7.0 men, > 5.7 women",
                "weights": "variable not named; MEC examination weight, 6 cycles (no fasting component)",
                "pregnancy": "not excluded (not stated)"},
            "notes": "second independent builder (b2), written before first execution"}

"""M1 second builder (b2), 94132d0c1a (source withheld). SIRI and CKD.
Spec: SIRI per 1 unit, CKD (ACR >= 30 or eGFR 2009 < 60), Model 3, NHANES 1999-March 2020, single median / mode imputation.
"""
import numpy as np
import pandas as pd

REC_ID = "94132d0c1a"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010",
          "2011-2012", "2013-2014", "2015-2016", "2017-2020"]
BIO = {"1999-2000": "LAB18", "2001-2002": "L40_B", "2003-2004": "L40_C"}


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["SIRI"][0](df).replace([np.inf, -np.inf], np.nan)
    df["y"] = df["ckd_2009"]

    df["educ"] = df.educ3.fillna("others").astype(object)
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["marital"] = mar.map({1: "married", 5: "never", 6: "partner", 2: "others", 3: "others", 4: "others"}).astype(object)
    df["smoke100"] = _flag(df, df.SMQ020 == 1, df.SMQ020.isin([1, 2]))
    y12 = lib.raw(df, s("ALQ"), ["ALQ101", "ALD100", "ALQ100"])
    df["alcohol"] = _flag(df, y12 == 1, y12.isin([1, 2]))
    df["tg_all"] = df.tg_serum
    stems = {**s("BIOPRO"), **BIO}
    df["phos"] = lib.raw(df, stems, ["LBXSPH", "LBDSPH"])
    df["cvd"] = df.cvd_history
    pos = (df.BPQ020 == 1) | (df.BPQ_med_now == 1) | (df.sbp > 130) | (df.dbp > 80)
    df["htn"] = _flag(df, pos, df.BPQ020.isin([1, 2]) | (df.sbp.notna() & df.dbp.notna()))
    oral = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = (df.DIQ010 == 1) | (df.DIQ050 == 1) | (oral == 1) | (df.hba1c > 6.5) | (df.glucose >= 126)
    df["dm"] = _flag(df, pos, df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose.notna())

    cancer = lib.raw(df, s("MCQ"), "MCQ220") == 1
    dom = (df.age >= 20) & (df.pregnant != 1) & ~cancer & df.uacr.notna() & df.egfr_ckdepi2009.notna() & df.x.notna()

    # single imputation on the analytic population: median (continuous), mode (categorical)
    df["pir_i"], df["bmi_i"] = df.pir, df.bmi
    for c in ["pir_i", "bmi_i", "tc", "tg_all", "ast", "alt", "uric_acid", "phos"]:
        df[c] = df[c].fillna(df.loc[dom, c].median())
    for c in ["marital", "smoke100", "alcohol", "cvd", "htn", "dm"]:
        df[c] = df[c].fillna(df.loc[dom, c].mode().iloc[0])

    terms = ["x", "female", "age"]
    terms += lib.dummies(df, "race1", "mexican_american")
    terms += lib.dummies(df, "educ", "lt_hs")
    terms += ["bmi_i", "smoke100", "alcohol", "uric_acid", "phos", "tc", "tg_all", "ast", "alt", "pir_i", "cvd"]
    terms += lib.dummies(df, "marital", "married")
    terms += ["dm", "htn"]

    df["w"] = lib.pooled_weight(df, "mec")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "UACR threshold": ">= 30 mg/g (reading_1)",
                "cycles": "1999-2000 to 2015-2016 plus 2017-March 2020 (reading_1)",
                "exclusions": "cancer MCQ220 == 1, age < 20, RIDEXPRG == 1, missing ACR, eGFR or SIRI",
                "imputation": "stated in Methods: median for continuous and mode for categorical covariates, computed unweighted on the analytic population after the exclusions",
                "triglycerides": "serum triglycerides of the biochemistry profile (LBXSTR), measured in the full MEC sample; the paper never mentions fasting and Table 1 gives a mean for all 41,089 participants",
                "weights": "MEC weights pooled by years (4-year weight 1999-2002, WTMECPRP x 3.2); no fasting restriction in the text",
                "marital status": "4 levels of Table 1 from DMDMARTL; 2017-2020 has only DMDMARTZ with merged levels, so it is missing there and mode imputed (Table 1 marital counts fall short of the total by about one release)",
                "alcohol": "yes/no = at least 12 drinks in any one year (ALQ100, ALD100, ALQ101); item absent in 2017-2020, mode imputed (Table 1 counts are short in the same way)",
                "smoking": ">= 100 cigarettes in lifetime yes/no (Table 1)",
                "education": "3 levels plus the level Others of Table 1 (refused, do not know, missing)",
                "age, BMI, PIR": "continuous (Methods list them without categories; Table 1 categories read as descriptive)",
                "hypertension": "self-report, mean SBP > 130 or DBP > 80 ('surpassed'), or current medication",
                "diabetes": "self-report, insulin or oral drug, HbA1c > 6.5 as written, fasting glucose >= 7.0 mmol/L (126 mg/dL)",
                "race": "RIDRETH1 5 groups"},
            "notes": "second independent builder (b2), written before first execution"}

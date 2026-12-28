"""M1 second builder (b2), 4b72270032 (source withheld). RAR and CKD.
Spec: RAR continuous, CKD (eGFR < 60 or albuminuria >= 30 mg/g), Model 3 of Table 2, NHANES 2005-2018, weighted.
"""
import numpy as np
import pandas as pd

REC_ID = "4b72270032"
CYCLES = ["2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["RAR"][0](df).replace([np.inf, -np.inf], np.nan)
    df["y"] = df["ckd_2009"]

    df["educ"] = df.educ3.fillna("no_record").astype(object)
    p = df.pir
    df["pir4"] = pd.Series(np.select([p <= 1.30, p <= 1.85, p <= 3.50, p > 3.50], ["1", "2", "3", "4"], default=""),
                           index=df.index).replace("", np.nan).astype(object)
    oral = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = (df.DIQ010 == 1) | (df.DIQ050 == 1) | (oral == 1) | (df.hba1c > 6.5) | (df.glucose_serum / 18.0 >= 11.1)
    df["dm"] = _flag(df, pos, df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose_serum.notna())

    terms = ["x", "age", "female", "bmi"]
    terms += lib.dummies(df, "race1", "mexican_american")
    terms += lib.dummies(df, "educ", "lt_hs")
    terms += lib.dummies(df, "pir4", "1")
    terms += lib.dummies(df, "smoking", "never")
    terms += ["hypertension_any_130", "cvd_history", "dm", "bun", "alt", "ast", "hba1c", "glucose_serum"]

    df["w"] = lib.pooled_weight(df, "mec")
    dom = (df.age >= 20) & df.x.notna() & df.uacr.notna() & df.egfr_ckdepi2009.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "estimate": "Table 2 Model 3, continuous RAR per 1 unit (reading_1)",
                "Model 3 covariates": "Table 2 footnote list (reading_1), 'glycosylated, hemoglobin' read as glycosylated hemoglobin (HbA1c)",
                "exclusions": "age < 20, missing creatinine or ACR, missing RAR, missing covariates; pregnancy not mentioned, so not excluded",
                "glucose": "serum glucose of the biochemistry profile (LBXSGL): the paper has it for all 29,847 participants and defines diabetes by random glucose",
                "weights": "MEC weight WTMEC2YR / 7, the smallest sample used (no fasting variable)",
                "eGFR equation": "CKD-EPI 2009 with race (version not stated)",
                "education": "3 levels as Methods define; the level 'No record' of Table 1 kept as own dummy. Table 1 counts suggest the authors cut DMDEDUC2 lower than they write; the written definition is used",
                "PIR": "4 groups as Methods define",
                "age, BMI": "continuous (Methods give no categories; Table 1 categories read as descriptive)",
                "hypertension": "diagnosis, mean BP >= 130/80 or medication (hypertension_any_130)",
                "diabetes": "diagnosis, HbA1c > 6.5 as written, random glucose >= 11.1 mmol/L (LBXSGL / 18), insulin or oral drug",
                "race": "RIDRETH1 5 groups"},
            "notes": "second independent builder (b2), written before first execution"}

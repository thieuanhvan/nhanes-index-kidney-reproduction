"""M1 second builder (b2), f6e85f9043 (source withheld).
Spec: CTI continuous per 1 unit, albuminuria UACR >= 30 mg/g, Model 3 (Table 2 footnote, 18 covariates, reading_1),
NHANES 1999-2010, unweighted (no weighting reported).
Sources (fulltext_txt/f6e85f9043.txt): population 2.1, CTI 2.2, outcome 2.3, covariates 2.4, models 2.5, Table 1 codings.
"""
import numpy as np
import pandas as pd

REC_ID = "f6e85f9043"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010"]


def _cat(df, name, conds, labels, known):
    df[name] = np.select(conds, labels, default="").astype(object)
    df.loc[~known, name] = np.nan
    df.loc[df[name] == "", name] = np.nan


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["CTI_mgdl"][0](df).replace([np.inf, -np.inf], np.nan)
    df["y"] = (df.uacr >= 30).astype(float).where(df.uacr.notna())

    # age (<60, >=60) as written in 2.4
    df["age60"] = (df.age >= 60).astype(float).where(df.age.notna())
    # marital: Table 1 "Married or living with partner" vs "Living alone"
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["married"] = np.where(mar.isin([1, 6]), 1.0, np.where(mar.isin([2, 3, 4, 5]), 0.0, np.nan))
    # PIR: Table 1 groups <1.3, 1.3-<3.5, >=3.5
    _cat(df, "pir3", [df.pir < 1.3, df.pir < 3.5, df.pir >= 3.5], ["low", "mid", "high"], df.pir.notna())
    # BMI: Table 1 groups <25, 25-<30, >=30
    _cat(df, "bmi3", [df.bmi < 25, df.bmi < 30, df.bmi >= 30], ["normal", "over", "obese"], df.bmi.notna())
    # low eGFR (CKD-EPI, version not stated: 2009 with race)
    df["low_egfr"] = (df.egfr_ckdepi2009 < 60).astype(float).where(df.egfr_ckdepi2009.notna())
    # physical activity: vigorous yes/no and moderate yes/no
    pad200 = lib.raw(df, s("PAQ"), "PAD200")
    pad320 = lib.raw(df, s("PAQ"), "PAD320")
    p605, p620 = lib.raw(df, s("PAQ"), "PAQ605"), lib.raw(df, s("PAQ"), "PAQ620")
    p650, p665 = lib.raw(df, s("PAQ"), "PAQ650"), lib.raw(df, s("PAQ"), "PAQ665")
    early = df.cycle.isin(["1999-2000", "2001-2002", "2003-2004", "2005-2006"])
    vig_e = np.where(pad200 == 1, 1.0, np.where(pad200.isin([2, 3]), 0.0, np.nan))
    mod_e = np.where(pad320 == 1, 1.0, np.where(pad320.isin([2, 3]), 0.0, np.nan))
    vig_l = np.where((p605 == 1) | (p650 == 1), 1.0, np.where(p605.isin([2]) & p650.isin([2]), 0.0, np.nan))
    mod_l = np.where((p620 == 1) | (p665 == 1), 1.0, np.where(p620.isin([2]) & p665.isin([2]), 0.0, np.nan))
    df["pa_vig"] = np.where(early, vig_e, vig_l)
    df["pa_mod"] = np.where(early, mod_e, mod_l)
    # alcohol: never (<12 drinks lifetime and in any year), former (>=12 but none past 12 months), current
    a100 = lib.raw(df, s("ALQ"), ["ALQ100", "ALD100", "ALQ101"])
    a110 = lib.raw(df, s("ALQ"), "ALQ110")
    a120 = lib.raw(df, s("ALQ"), "ALQ120Q")
    a120 = a120.where(a120 <= 365)
    ever = (a100 == 1) | (a110 == 1)
    never = (a100 == 2) & (a110 == 2)
    _cat(df, "alc", [never, ever & (a120 == 0), ever & (a120 > 0)], ["never", "former", "current"],
         never | (ever & a120.notna()))
    # diabetes: physician diagnosis, FPG >= 7.0 mmol/L, HbA1c >= 6.5 %, OGTT 2-h >= 11.1 mmol/L (2005-2010 file)
    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    pos = (df.DIQ010 == 1) | (df.glucose >= 126) | (df.hba1c >= 6.5) | (ogtt >= 200)
    obs = df.DIQ010.isin([1, 2, 3]) | df.glucose.notna() | df.hba1c.notna()
    df["dm"] = np.where(pos, 1.0, np.where(obs, 0.0, np.nan))

    terms = ["x", "age60", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += lib.dummies(df, "bmi3", "normal")
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += ["married"]
    terms += lib.dummies(df, "pir3", "low")
    terms += ["low_egfr", "uric_acid", "albumin_serum", "tg", "ldl", "dm"]
    terms += lib.dummies(df, "alc", "never")
    terms += ["pa_vig", "pa_mod"]
    terms += lib.dummies(df, "smoking", "never")
    terms += ["alt", "ast"]
    dom = df.x.notna() & df.uacr.notna() & (df.pregnant != 1)
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": None,
            "readings": {
                "covariate list": "Table 2 footnote Model 3, 18 covariates, no hypertension (reading_1)",
                "albuminuria threshold": "UACR >= 30 mg/g as written",
                "age limit": "none stated: no age restriction in domain (adult-only covariates education and marital status restrict via complete case)",
                "age coding": "binary <60 / >=60 as written in 2.4",
                "race": "RIDRETH1 5 groups as in Table 1, ref non-Hispanic white",
                "education": "3 groups as in Table 1 (under high school, high school or equivalent, above), DMDEDUC2",
                "marital status": "2 groups as in Table 1: married or living with partner (DMDMARTL 1, 6) vs living alone (2-5)",
                "PIR": "3 groups as in Table 1: <1.3, 1.3-<3.5, >=3.5",
                "BMI": "3 groups as in Table 1: <25, 25-<30, >=30 (no coding in 2.4; Table 1 coding used)",
                "low eGFR": "CKD-EPI 2009 with race (version not stated), eGFR < 60",
                "physical activity": "two binary terms vigorous yes/no and moderate yes/no; 1999-2006 PAD200/PAD320 (30-day leisure, 3 unable = no), 2007-2010 GPAQ work or recreation (PAQ605/650, PAQ620/665)",
                "alcohol": "never/former/current as defined in 2.4 from ALQ100 (ALD100, ALQ101), ALQ110, ALQ120Q (0 = none in past 12 months)",
                "smoking": "never/former/current (SMQ020, SMQ040)",
                "diabetes": "DIQ010 = 1, FPG >= 126 mg/dL, HbA1c >= 6.5 %, OGTT 2-h >= 200 mg/dL; no medication criterion (not stated)",
                "TG, LDL-C, uric acid, albumin, ALT, AST": "continuous, NHANES units (mg/dL, g/dL, U/L)",
                "pregnancy": "RIDEXPRG = 1 excluded",
                "weighting": "unweighted (none reported)",
                "missing covariates": "paper used multiple imputation; here complete case (fit default)",
            },
            "notes": "b2 independent builder; CTI uses CRP in mg/dL (crp_mgL / 10) as in the formula"}

"""M1 second builder (b2), c48bec549c (source withheld). FSI and albuminuria.
Spec: FSI continuous per 1 unit, albuminuria ACR > 30 mg/g, Model 3, NHANES 1999-2018, fasting subsample weights.
Sources in fulltext_txt/c48bec549c.txt: population line 12, FSI line 18, outcome line 22, covariates line 25,
weights and models line 28, Table 1 lines 123-183, Table 2 footnote line 193.
"""
import numpy as np
import pandas as pd

REC_ID = "c48bec549c"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010",
          "2011-2012", "2013-2014", "2015-2016", "2017-2018"]
EARLY_PA = ["1999-2000", "2001-2002", "2003-2004", "2005-2006"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    # exposure: FSI from the locked index function (recon CFG key "FSI")
    df["x"] = lib.INDEX["FSI"][0](df)
    # outcome: ACR > 30 mg/g (reading_1)
    df["y"] = (df.uacr > 30).astype(float).where(df.uacr.notna())

    # diabetes (covariate): self-reported diagnosis, FPG >= 7.0 mmol/L (126 mg/dL), HbA1c >= 6.5 %, OGTT 2 h >= 11.1 mmol/L (200 mg/dL)
    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    pos = (df.DIQ010 == 1) | (df.glucose >= 126) | (df.hba1c >= 6.5) | (ogtt >= 200)
    obs = df.DIQ010.isin([1, 2, 3]) | df.glucose.notna() | df.hba1c.notna() | ogtt.notna()
    df["dm_cov"] = _flag(df, pos, obs)
    # hypertension (covariate): self-report, antihypertensive medication, SBP >= 130 or DBP >= 80
    df["htn_cov"] = df["hypertension_any_130"]
    # hyperlipidemia (NCEP): TG >= 150, TC >= 200, LDL >= 130, HDL <= 50 (women) / <= 40 (men), mg/dL
    hdl_low = ((df.female == 1) & (df.hdl <= 50)) | ((df.female == 0) & (df.hdl <= 40))
    pos = (df.tg >= 150) | (df.tc >= 200) | (df.ldl >= 130) | hdl_low
    obs = df.tg.notna() & df.tc.notna() & df.hdl.notna()
    df["hyperlip"] = _flag(df, pos, obs)

    # alcohol: non-drinker (<12 drinks lifetime and in any one year), former (>=12 but none in past 12 months), current
    a = s("ALQ")
    y12 = lib.raw(df, a, ["ALQ101", "ALD100", "ALQ100"])
    life12 = lib.raw(df, a, "ALQ110")
    freq = lib.raw(df, a, "ALQ120Q")
    freq = freq.where(~freq.isin([777, 999]))
    ever12 = (y12 == 1) | (life12 == 1)
    never12 = (y12 == 2) & (life12 == 2)
    alc = np.select([never12, ever12 & (freq == 0), ever12 & (freq >= 1)], ["never", "former", "current"], default="")
    # 2017-2018: the 12-drink questions are not asked; ALQ111 ever had a drink, ALQ121 past-12-month frequency (0 = never)
    a111 = lib.raw(df, a, "ALQ111")
    a121 = lib.raw(df, a, "ALQ121")
    a121 = a121.where(~a121.isin([77, 99]))
    alc_j = np.select([a111 == 2, (a111 == 1) & (a121 == 0), (a121 >= 1) & (a121 <= 10)], ["never", "former", "current"], default="")
    is_j = (df.cycle == "2017-2018").to_numpy()
    alc = np.where(is_j, alc_j, alc)
    df["alcohol"] = pd.Series(alc, index=df.index).replace("", np.nan).astype(object)

    # physical activity: vigorous yes/no, moderate yes/no
    p = s("PAQ")
    early = df.cycle.isin(EARLY_PA)
    pad200, pad320 = lib.raw(df, p, "PAD200"), lib.raw(df, p, "PAD320")
    q605, q650 = lib.raw(df, p, "PAQ605"), lib.raw(df, p, "PAQ650")
    q620, q665 = lib.raw(df, p, "PAQ620"), lib.raw(df, p, "PAQ665")
    vig_e = _flag(df, pad200 == 1, pad200.isin([1, 2, 3]))
    mod_e = _flag(df, pad320 == 1, pad320.isin([1, 2, 3]))
    vig_l = _flag(df, (q605 == 1) | (q650 == 1), q605.isin([1, 2]) | q650.isin([1, 2]))
    mod_l = _flag(df, (q620 == 1) | (q665 == 1), q620.isin([1, 2]) | q665.isin([1, 2]))
    df["vig"] = vig_e.where(early, vig_l)
    df["mod"] = mod_e.where(early, mod_l)

    # education 3 levels (under high school / high school or equivalent / above high school); age 18-19 from DMDEDUC3
    ed3 = lib.raw(df, s("DEMO"), "DMDEDUC3")
    ed_y = pd.Series(np.select([ed3.isin(list(range(0, 13)) + [55, 66]), ed3.isin([13, 14]), ed3 == 15],
                               ["lt_hs", "hs_ged", "gt_hs"], default=""), index=df.index).replace("", np.nan)
    df["educ"] = df.educ3.where(df.age >= 20, ed_y).astype(object)
    # marital status: married or living with partner vs living alone
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["married"] = _flag(df, mar.isin([1, 6]), mar.isin([1, 2, 3, 4, 5, 6]))

    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += ["bmi"]
    terms += lib.dummies(df, "educ", "lt_hs")
    terms += ["married", "pir", "albumin_serum", "uric_acid", "hyperlip", "dm_cov"]
    terms += lib.dummies(df, "alcohol", "never")
    terms += ["htn_cov", "vig", "mod"]
    terms += lib.dummies(df, "smoking", "never")
    terms += ["egfr_ckdepi2009"]

    df["w"] = lib.pooled_weight(df, "fasting")
    dom = (df.age >= 18) & (df.pregnant != 1) & df.x.notna() & df.uacr.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "exposure scale": "FSI continuous, OR per 1 unit (reading_1)",
                "albuminuria threshold": "UACR > 30 mg/g (reading_1)",
                "FSI hypertension and diabetes inputs": "locked index function lib.INDEX['FSI'] (hypertension_any_140, diabetes_any) as the brief requires; the paper's covariate definitions are used only for the covariates",
                "age limit": "participants younger than 18 excluded, so age >= 18",
                "pregnancy": "RIDEXPRG == 1 excluded",
                "diabetes covariate": "DIQ010 == 1 or FPG >= 126 mg/dL or HbA1c >= 6.5 or OGTT LBXGLT >= 200 (OGTT files 2005-2016); medication not in the paper's list",
                "hypertension covariate": "self-report, antihypertensive medication (BPQ050A), SBP >= 130 or DBP >= 80 (hypertension_any_130)",
                "hyperlipidemia": "TG >= 150 or TC >= 200 or LDL >= 130 or HDL <= 50 women / <= 40 men (mg/dL); 0 needs TG, TC, HDL observed",
                "alcohol": "never/former/current from ALQ101 (ALD100, ALQ100), ALQ110, ALQ120Q; 2017-2018 from ALQ111 and ALQ121 (12-drink items not asked)",
                "physical activity": "vigorous and moderate yes/no: 1999-2006 PAD200/PAD320 (3 unable = no), 2007-2018 work or recreational GPAQ items (PAQ605/650, PAQ620/665)",
                "education": "3 levels as Table 1; age 18-19 mapped from DMDEDUC3 (grade <= 12 no diploma = under high school, 13-14 = high school/GED, 15 = above)",
                "marital status": "married or living with partner (DMDMARTL 1, 6) vs living alone (2-5)",
                "continuous covariates": "age, BMI, PIR, albumin, uric acid, eGFR entered continuous (methods list them without categories; Table 1 categories read as descriptive)",
                "race": "RIDRETH1 5 groups",
                "eGFR equation": "CKD-EPI 2009 with race (equation not stated)",
                "weights": "fasting subsample weights, 4-year WTSAF4YR for 1999-2002 (2/10 share) and WTSAF2YR otherwise (as written)"},
            "notes": "second independent builder (b2), written before first execution"}

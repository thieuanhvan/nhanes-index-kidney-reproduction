"""M1 second builder (b2), ba21203b93 (source withheld). FPSA/TPSA and DKD in men with diabetes.
Spec: FPSA/TPSA (x 10^2) tertiles, T3 vs T2 (reference T2), Model IV, NHANES 2001-2010, no survey weighting reported.
Sources in fulltext_txt/ba21203b93.txt: population line 17, exposure/DM/CKD lines 20-21, covariates line 24,
missing-data handling and models lines 27-28, Table 1 lines 94-137, Table 3 footnote line 205.
"""
import numpy as np
import pandas as pd

REC_ID = "ba21203b93"
CYCLES = ["2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["FPSA_TPSA"][0](df)
    df["y"] = df["ckd_2009"]   # UACR >= 30 and/or eGFR < 60 (CKD-EPI 2009 with race)

    # diabetes: HbA1c >= 6.5; OGTT 2 h >= 200; FPG >= 126; random glucose >= 200; self-report; insulin or pills
    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    pos = ((df.hba1c >= 6.5) | (ogtt >= 200) | (df.glucose >= 126) | (df.glucose_serum >= 200)
           | (df.DIQ010 == 1) | (df.DIQ050 == 1) | (df.DIQ070 == 1))
    obs = df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose.notna() | df.glucose_serum.notna()
    df["dm"] = _flag(df, pos, obs)

    # prostate cancer: MCQ220 == 1 with any MCQ230A-D == 30 (prostate)
    m = s("MCQ")
    pca = pd.Series(False, index=df.index)
    for c in ["MCQ230A", "MCQ230B", "MCQ230C", "MCQ230D"]:
        pca |= lib.raw(df, m, c) == 30
    pca &= lib.raw(df, m, "MCQ220") == 1

    # triglycerides: serum biochemistry TG (LBXSTR); the paper lost only 4 men to missing TG, so not the fasting subsample
    df["tg_use"] = df["tg_serum"]

    dom = ((df.female == 0) & (df.dm == 1) & df.psa_total.notna() & df.psa_free.notna() & df.x.notna()
           & df.y.notna() & ~pca & df.hba1c.notna() & df.waist.notna() & df.tc.notna() & df.tg_use.notna())

    # covariates as categorised in the paper
    df["age_gt60"] = (df.age > 60).astype(float).where(df.age.notna())
    df["race"] = df["race1"]
    df["educ_gt_hs"] = df.educ_raw.isin([4, 5]).astype(float).where(df.educ_raw.notna())
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["married"] = _flag(df, mar.isin([1, 6]), mar.isin([1, 2, 3, 4, 5, 6]))
    df["bmi_cat"] = pd.Series(np.select([df.bmi < 25, df.bmi <= 30, df.bmi > 30], ["lt25", "25to30", "gt30"], default=""),
                              index=df.index).replace("", np.nan).astype(object)
    df["smoker"] = _flag(df, df.SMQ020 == 1, df.SMQ020.isin([1, 2]))
    d12 = lib.raw(df, s("ALQ"), ["ALQ101", "ALD100"])
    df["drinker"] = _flag(df, d12 == 1, d12.isin([1, 2]))
    df["stroke"] = _flag(df, df.MCQ160F == 1, df.MCQ160F.isin([1, 2]))
    df["heart"] = _flag(df, df.MCQ160C == 1, df.MCQ160C.isin([1, 2]))
    df["htn"] = _flag(df, (df.sbp >= 140) | (df.dbp >= 90) | (df.BPQ020 == 1),
                      df.BPQ020.isin([1, 2]) | (df.sbp.notna() & df.dbp.notna()))

    # missing covariates (< 5 %): mean (continuous) or median (skewed, reported as median) or mode (categorical), within the domain
    for c in ["age_gt60", "race", "educ_gt_hs", "married", "bmi_cat", "smoker", "drinker", "stroke", "heart", "htn"]:
        md = df.loc[dom, c].mode()
        if len(md):
            df.loc[dom & df[c].isna(), c] = md.iloc[0]
    df.loc[dom & df.hdl.isna(), "hdl"] = df.loc[dom, "hdl"].median()

    # exposure tertiles on the domain (unweighted), reference = middle tertile T2
    _, cuts = lib.quantile_dummies(df, "x", dom, k=3)
    g = df["x_qgroup"]
    df["x_t1"] = (g == 1).astype(float).where(g.notna())
    df["x_t3"] = (g == 3).astype(float).where(g.notna())

    terms = ["x_t1", "x_t3", "age_gt60"]
    terms += lib.dummies(df, "race", "mexican_american")
    terms += ["educ_gt_hs", "married"]
    terms += lib.dummies(df, "bmi_cat", "lt25")
    terms += ["waist", "smoker", "drinker", "stroke", "heart", "htn", "tc", "tg_use", "hdl", "hba1c"]

    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x_t3", "weight": None,
            "readings": {
                "main estimate": "FPSA/TPSA x 100, Model IV, T3 vs T2 (reading_1)",
                "covariate list": "Table 3 footnote Model IV, 15 covariates (reading_1)",
                "continuous vs category": "tertile contrast T3 vs T2 (reading_1); tertiles cut unweighted on the domain",
                "weighting": "none (no survey weighting reported; spec weight_variable null)",
                "diabetes": "HbA1c >= 6.5, OGTT >= 200 (2005-2010 files), FPG >= 126, random serum glucose LBXSGL >= 200, DIQ010 == 1, DIQ050 == 1, DIQ070 == 1",
                "DKD": "CKD among diabetic men: UACR >= 30 and/or eGFR < 60, CKD-EPI 2009 with race (equation not stated); needs both inputs",
                "prostate cancer": "MCQ220 == 1 and any MCQ230A-D == 30",
                "age": "no age limit stated; PSA measured in men 40+ only",
                "listed exclusions": "missing HbA1c, waist, TC, TG excluded in the domain",
                "triglycerides": "serum biochemistry TG LBXSTR (paper excluded only 4 for missing TG, inconsistent with the fasting subsample)",
                "missing covariates": "paper: mean or median imputation (< 5 % missing); categorical by mode, HDL by median (reported as median), within the domain",
                "age coding": "<= 60 vs > 60 as defined in the paper's variable section",
                "race": "RIDRETH1 5 groups, reference Mexican American (Table 2)",
                "education": "> high school vs <= high school (DMDEDUC2 4-5 vs 1-3)",
                "marital status": "married or living with partner vs other (2 levels as Tables 1-2)",
                "BMI": "< 25, 25-30, > 30 (30 exactly in 25-30)",
                "smoking": ">= 100 cigarettes lifetime (SMQ020) yes/no",
                "drinking": ">= 12 drinks in a year (ALQ101, ALD100 in 2001-2002) yes/no",
                "heart disease": "coronary heart disease MCQ160C",
                "stroke": "MCQ160F",
                "hypertension": "SBP >= 140 and/or DBP >= 90 or physician diagnosis BPQ020 (no medication item)",
                "lipids and HbA1c": "TC, TG, HDL (mg/dL) and HbA1c continuous"},
            "notes": f"second independent builder (b2), written before first execution; tertile cuts {[int(float(c) * 1000) / 1000 for c in cuts]}"}

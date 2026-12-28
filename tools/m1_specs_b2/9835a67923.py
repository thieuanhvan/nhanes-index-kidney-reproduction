"""M1 second builder (b2), 9835a67923 (source withheld). DOBS quartiles and DN.
Spec: DOBS Q4 vs Q1, DN = UACR > 30 mg/g among participants with diabetes, Model 3 before PSM, NHANES 2001-2010.
"""
import numpy as np
import pandas as pd

REC_ID = "9835a67923"
CYCLES = ["2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    import diet_indices_i139 as di
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.DIET[REC_ID](df, reading=1)
    df["y"] = (df.uacr > 30).astype(float).where(df.uacr.notna())
    kcal = di.diet(df, "mean")["kcal"]

    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    dm = ((df.glucose >= 126) | (df.hba1c >= 6.5) | (df.DIQ010 == 1) | (ogtt >= 200) | (df.DIQ050 == 1) | (pills == 1))
    inflam = df[["wbc", "lymph_n", "mono_n", "neut_n", "platelets", "crp_mgL"]].notna().all(axis=1)

    df["race4"] = df.race1.replace({"other_hispanic": "other", "other_multi": "other"})
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["marital"] = mar.map({1: "partnered", 6: "partnered", 2: "previously", 3: "previously", 4: "previously", 5: "never"}).astype(object)
    df["htn_cov"] = _flag(df, (df.sbp >= 130) | (df.dbp >= 80) | (df.BPQ_med_now == 1), df.sbp.notna() & df.dbp.notna())

    # weight: WTDR2D when both recalls are complete, else WTDRD1; each divided by 5
    d1 = dict(s("DR1TOT")); d1["2001-2002"] = "DRXTOT_B"
    d2 = s("DR2TOT")
    w1, w2 = lib.raw(df, d1, "WTDRD1"), lib.raw(df, d1, "WTDR2D")
    two = (lib.raw(df, d1, "DR1DRSTZ") == 1) & (lib.raw(df, d2, "DR2DRSTZ") == 1) & (w2 > 0)
    df["w"] = (w2.where(two, w1) / 5).fillna(0.0)

    dom = ((df.pregnant != 1) & dm & df.uacr.notna() & df.egfr_ckdepi2009.notna() & df.x.notna()
           & kcal.between(500, 5000) & inflam)
    qn, cuts = lib.quantile_dummies(df, "x", dom, 4)
    terms = qn + ["age", "female"] + lib.dummies(df, "race4", "nh_white") + lib.dummies(df, "marital", "never")
    terms += ["bmi", "htn_cov"] + lib.dummies(df, "smoking", "never")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x_q4", "weight": "w",
            "readings": {
                "exposure scale": "Q4 vs Q1, Model 3, before PSM (reading_1); quartiles cut unweighted on the domain",
                "exposure": "DOBS from lib.DIET reading 1",
                "outcome": "UACR > 30 mg/g; eGFR only has to be present (listed exclusion)",
                "age limit": "none stated, none applied; children leave through missing covariates (marital status, smoking)",
                "diabetes": "FBG >= 126, HbA1c >= 6.5, diagnosis, OGTT >= 200 (2005-2010 files), pills or insulin",
                "energy": "mean of the valid recalls, 500 to 5000 kcal/day kept",
                "inflammatory factors": "WBC, lymphocytes, monocytes, neutrophils, platelets and CRP all present (mediators and INFLA-score inputs)",
                "race": "4 groups of Table 1", "marital status": "3 groups of Table 1, never married as reference",
                "age and BMI": "continuous (Table 1 means)",
                "hypertension": "SBP >= 130 or DBP >= 80 or current antihypertensive drug (no self-report in the paper's list); 0 needs both pressures measured",
                "smoking": "never, former, current",
                "weights": "WTDR2D when both recalls are complete (status 1), else WTDRD1, x 1/5; 2001-2002 has one recall, WTDRD1",
                "missing data": "main analysis complete case; multiple imputation is a sensitivity analysis, not applied"},
            "notes": "second independent builder (b2), written before first execution"}

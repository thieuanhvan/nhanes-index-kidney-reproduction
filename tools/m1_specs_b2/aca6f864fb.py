"""M1 second builder (b2), aca6f864fb (source withheld). OBS quartiles and CKD.
Spec: OBS Q4 vs Q1, CKD = eGFR < 60 (CKD-EPI 2009) or ACR > 30 mg/g, Model 3, NHANES 2005-2018, age >= 18.
"""
import numpy as np
import pandas as pd

REC_ID = "aca6f864fb"
CYCLES = ["2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.DIET[REC_ID](df, reading=1)
    e = df.egfr_ckdepi2009
    df["y"] = ((e < 60) | (df.uacr > 30)).astype(float).where(e.notna() & df.uacr.notna())

    df["race4"] = df.race1.replace({"other_hispanic": "other", "other_multi": "other"})
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["marital"] = mar.map({1: "partnered", 6: "partnered", 2: "previously", 3: "previously", 4: "previously", 5: "never"}).astype(object)
    p = df.pir
    df["pirg"] = pd.Series(np.select([p < 1.3, p < 3.5, p >= 3.5], ["p1_low", "p2_mid", "p3_high"], default=""),
                           index=df.index).replace("", np.nan).astype(object)
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    drug = (df.DIQ050 == 1) | (pills == 1)
    pos = drug | (df.DIQ010 == 1) | (df.hba1c >= 6.5) | (df.glucose >= 126) | (df.glucose_serum >= 200) | (ogtt >= 200)
    df["dm_cov"] = _flag(df, pos, df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose.notna())
    df["glyc_drug"] = _flag(df, drug, df.DIQ010.isin([1, 2, 3]))
    df["htn_cov"] = df["hypertension_any_140"]
    q040 = lib.raw(df, s("BPQ"), "BPQ040A")
    df["bp_drug"] = _flag(df, df.BPQ_med_now == 1, (df.BPQ020 == 2) | (q040 == 2) | (df.BPQ_med_now == 2))
    chol_rx = lib.raw(df, s("BPQ"), "BPQ100D")
    hdl_low = ((df.female == 0) & (df.hdl <= 40)) | ((df.female == 1) & (df.hdl <= 50))
    pos = (df.tg >= 150) | (df.tc >= 200) | (df.ldl >= 130) | hdl_low | (chol_rx == 1)
    df["hyperlip"] = _flag(df, pos, df.tc.notna() & df.hdl.notna())
    items = pd.DataFrame({i: lib.raw(df, s("DPQ"), f"DPQ0{i}0") for i in range(1, 10)})
    phq = items.where(items.isin([0, 1, 2, 3])).sum(axis=1, min_count=9)
    df["depress"] = _flag(df, phq >= 5, phq.notna())
    sl = lib.raw(df, s("SLQ"), ["SLD010H", "SLD012"])
    df["sleep_h"] = sl.where(sl <= 24)

    dom = (df.age >= 18) & df.x.notna() & df.y.notna()
    qn, cuts = lib.quantile_dummies(df, "x", dom, 4)
    terms = qn + ["age", "female"] + lib.dummies(df, "race4", "nh_white") + lib.dummies(df, "marital", "partnered")
    terms += lib.dummies(df, "educ3", "lt_hs") + lib.dummies(df, "pirg", "p1_low")
    terms += ["dm_cov", "htn_cov", "hyperlip", "cvd_history", "depress", "sleep_h", "glyc_drug", "bp_drug"]
    df["w"] = lib.pooled_weight(df, "mec")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x_q4", "weight": "w",
            "readings": {
                "ACR threshold": "strictly > 30 mg/g (reading_1)",
                "weight": "2-year weight / 7, variable unspecified; MEC weight used (lib.pooled_weight)",
                "model": "Model 3 (reading_1)",
                "exposure": "OBS from lib.DIET reading 1, at least 16 components; quartiles cut unweighted on the domain",
                "outcome": "both eGFR and ACR required ('incomplete data of CKD' excluded)",
                "age": "continuous (Table 1 mean); domain age >= 18, education from DMDEDUC2 (asked at 20+), so ages 18-19 leave through incomplete covariates",
                "race": "4 groups: White, Black, Mexican American, other",
                "marital status": "partnered (1, 6), divorced/separated/widowed (2-4), never (5)",
                "PIR": "3 categories, 3.5 in the upper one as in Table 1",
                "depression": "PHQ-9 >= 5: cut point not in the text; Table 1 splits 76.98 / 23.02 percent with the 23.02 group falling over OBS quartiles, which is the size of PHQ-9 >= 5, not >= 10; all 9 items required",
                "sleep": "continuous hours, SLD010H 2005-2014, SLD012 (weekday) 2015-2018",
                "diabetes": "drug or insulin, diagnosis, HbA1c >= 6.5, fasting glucose >= 126, random (biochemistry) glucose >= 200, OGTT >= 200",
                "hypertension": "medication, diagnosis, SBP >= 140 or DBP >= 90",
                "hyperlipidemia": "BPQ100D, TC >= 200, fasting TG >= 150, LDL >= 130, HDL <= 50 women / <= 40 men; 0 needs TC and HDL measured",
                "CVD": "MCQ160B-F any yes; 0 needs all five answered",
                "drugs": "hypoglycemic = DIQ050 or DIQ070/DID070 yes; antihypertensive = BPQ050A yes, skip-pattern no = 0",
                "missing data": "main analysis complete case; multiple imputation is a sensitivity analysis in the paper, not applied"},
            "notes": "second independent builder (b2), written before first execution"}

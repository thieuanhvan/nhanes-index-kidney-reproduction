"""M1 second builder (b2), b966d3cfdc (source withheld).
Spec: OBS Q4 vs Q1, CKD (eGFR < 60 or ACR >= 30), Model 3, adults >= 18 with diabetes, NHANES 2007-2018, weighted.
Sources in fulltext_txt/b966d3cfdc.txt: participants (lines 573-581), OBS (lines 698-715), diabetes and CKD (716-725),
covariates (726-734), statistics (745-759), Table 2 (lines 124-167).
"""
import numpy as np

REC_ID = "b966d3cfdc"
CYCLES = ["2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def build(lib):
    df = lib.table(CYCLES)
    df["obs"] = lib.DIET[REC_ID](df, reading=1)
    # CKD: eGFR < 60 or ACR >= 30 (either criterion, spec reading_1); CKD-EPI version not stated -> 2009 with race
    e = df.egfr_ckdepi2009
    df["y"] = ((df.uacr >= 30) | (e < 60)).astype(float).where(df.uacr.notna() & e.notna())
    # diabetes: self-report, FPG >= 7.0 mmol/L, HbA1c >= 6.5 %, OGTT 2-h >= 11.1 mmol/L, insulin or diabetes pills
    s = lib.stems
    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = ((df.DIQ010 == 1) | (df.glucose >= 126) | (df.hba1c >= 6.5) | (ogtt >= 200)
           | (df.DIQ050 == 1) | (pills == 1))
    df["dm"] = pos.astype(float)
    # hypertension (covariate): SBP >= 140 or DBP >= 90 or antihypertensive drugs (no self-report criterion in the paper)
    med = df.BPQ_med_now == 1
    hpos = (df.sbp >= 140) | (df.dbp >= 90) | med
    df["htn"] = np.where(hpos, 1.0, np.where(df.sbp.notna() & df.dbp.notna(), 0.0, np.nan))
    # smoking yes/no: smoked >= 100 cigarettes in life (SMQ020)
    df["smk"] = np.where(df.SMQ020 == 1, 1.0, np.where(df.SMQ020 == 2, 0.0, np.nan))
    df["bmi_gt30"] = (df.bmi > 30).astype(float).where(df.bmi.notna())
    dom = (df.age >= 18) & (df.dm == 1) & df.obs.notna() & df.uacr.notna() & e.notna()
    q, cuts = lib.quantile_dummies(df, "obs", dom, k=4, prefix="obs_q")
    terms = q + ["age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += ["htn", "smk", "bmi_gt30", "u_cr", "uric_acid", "albumin_serum", "bilirubin_umol", "tc", "bun"]
    df["w"] = lib.pooled_weight(df, "mec")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "obs_q4", "weight": "w",
            "readings": {
                "estimate": "Model 3 Q4 vs Q1 (spec reading_1)",
                "cycles": "six two-year cycles 2007-2018 (spec reading_1)",
                "CKD": "eGFR < 60 or ACR >= 30 mg/g, either criterion (spec reading_1)",
                "eGFR equation": "CKD-EPI version not stated: 2009 with race (brief rule 5)",
                "OBS": "lib.DIET reading 1 (day-1 recall, leisure PA, Table 5 fixed sex-specific cut points, all 17 required)",
                "quartiles": "unweighted quartiles of OBS cut on the domain; Q1 <= P25, Q4 > P75 as written",
                "diabetes": "self-report DIQ010 = 1, FPG >= 126 mg/dL, HbA1c >= 6.5, OGTT 2-h LBXGLT >= 200 mg/dL "
                            "(2007-2016 only; no OGTT file in 2017-2018), insulin DIQ050 = 1 or pills DIQ070 = 1; "
                            "borderline DIQ010 = 3 not counted",
                "age": ">= 18",
                "hypertension": "as written: SBP >= 140 or DBP >= 90 or antihypertensive drugs (BPQ050A); self-report "
                                "diagnosis alone not included; missing when BP not measured and no medication",
                "smoking": "Yes/No = smoked at least 100 cigarettes in life (SMQ020), NHANES convention",
                "BMI": "two groups, > 30 vs <= 30",
                "race": "RIDRETH1 5 groups, reference non-Hispanic white",
                "education": "3 levels (lt_hs, hs_ged, gt_hs), reference less than high school",
                "labs": "UCR (urine creatinine URXUCR), UA, ALB, TBIL (LBDSTBSI), TC, BUN entered linearly",
                "survey weighting": "'recommended sample weight' not named: pooled MEC weight (lib kinds are interview/mec/"
                                    "fasting; the dietary day-1 weight WTDRD1 is not among them; fasting labs are not required "
                                    "by any term)"},
            "notes": "b2 independent builder 10/12/2026. OGTT read from OGTT_E..OGTT_I via lib.raw; diabetes pills column "
                     "DIQ070 (DID070 kept as fallback name)."}

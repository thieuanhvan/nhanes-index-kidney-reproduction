"""M1 second builder (b2), fad26f18b1 (source withheld).
Spec: HALP score continuous per 1 point, CKD (ACR >= 30 mg/g or eGFR CKD-EPI 2009 < 60, single visit), Model 3,
NHANES 2009-2018, weighted (survey design and sampling weights, variable not named).
Sources (fulltext_txt/fad26f18b1.txt): exclusions lines 145-150, HALP 152-155, CKD 157-161, covariates 167-191,
models and weights 252-268.
"""
import numpy as np
import pandas as pd

REC_ID = "fad26f18b1"
CYCLES = ["2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]
ALQ121_DAYS = {0: 0.0, 1: 365.0, 2: 286.0, 3: 182.0, 4: 104.0, 5: 52.0, 6: 30.0, 7: 12.0, 8: 9.0, 9: 4.5, 10: 1.5}
TG, CH = 88.57, 38.67  # mg/dL per mmol/L


def _cat(df, name, conds, labels, known):
    df[name] = np.select(conds, labels, default="").astype(object)
    df.loc[~known, name] = np.nan
    df.loc[df[name] == "", name] = np.nan


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["HALP"][0](df).replace([np.inf, -np.inf], np.nan)
    e = df.egfr_ckdepi2009
    df["y"] = ((df.uacr >= 30) | (e < 60)).astype(float).where(df.uacr.notna() & e.notna())

    df["age60"] = (df.age >= 60).astype(float).where(df.age.notna())
    _cat(df, "pir3", [df.pir < 1, df.pir <= 4, df.pir > 4], ["low", "mid", "high"], df.pir.notna())
    df["educ_gths"] = np.where(df.educ_raw.isin([4, 5]), 1.0, np.where(df.educ_raw.isin([1, 2, 3]), 0.0, np.nan))
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["marital"] = mar.map({1: "married", 2: "widowed", 3: "divorced", 4: "separated", 5: "never", 6: "partner"})
    _cat(df, "bmi3", [df.bmi < 25, df.bmi < 30, df.bmi >= 30], ["normal", "over", "obese"], df.bmi.notna())
    df["smk"] = np.where(df.SMQ020 == 1, 1.0, np.where(df.SMQ020 == 2, 0.0, np.nan))
    # drinking yes/no: annual intake above 12 drinks; 2009-2016 ALQ101 (>= 12 drinks in any one year);
    # 2017-2018 (no ALQ101): past-year days (ALQ121 midpoint) x drinks per drinking day (ALQ130) > 12, never drank = no
    a101 = lib.raw(df, s("ALQ"), "ALQ101")
    old = np.where(a101 == 1, 1.0, np.where(a101 == 2, 0.0, np.nan))
    a111 = lib.raw(df, s("ALQ"), "ALQ111")
    a121 = lib.raw(df, s("ALQ"), "ALQ121")
    a130 = lib.raw(df, s("ALQ"), "ALQ130")
    a130 = a130.where(a130 < 77)
    days = a121.map(ALQ121_DAYS)
    tot = pd.Series(np.where(days == 0, 0.0, days * a130), index=df.index)
    new = np.where(a111 == 2, 0.0, np.where(tot > 12, 1.0, np.where(tot.notna(), 0.0, np.nan)))
    df["drink"] = np.where(df.cycle == "2017-2018", new, old)
    # hypertension: SBP >= 140, DBP >= 90, self-report, current antihypertensive medication
    df["htn"] = df.hypertension_any_140
    # DM: HbA1c >= 6.5, FPG >= 7.0 mmol/L, diagnosis, DM medication or insulin
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = (df.hba1c >= 6.5) | (df.glucose >= 126) | (df.DIQ010 == 1) | (pills == 1) | (df.DIQ050 == 1)
    obs = df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose.notna()
    df["dm"] = np.where(pos, 1.0, np.where(obs, 0.0, np.nan))
    # CVD: CHF, CHD, angina, heart attack
    cv = df[["MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E"]]
    df["cvd"] = np.where((cv == 1).any(axis=1), 1.0, np.where(cv.isin([1, 2]).all(axis=1), 0.0, np.nan))
    # dyslipidemia: TC >= 5.2, TG >= 1.7, LDL >= 3.4, HDL <= 1.0 mmol/L, self-reported high cholesterol, lipid-lowering drug
    b080 = lib.raw(df, s("BPQ"), "BPQ080")
    b100d = lib.raw(df, s("BPQ"), "BPQ100D")
    pos = ((df.tc / CH >= 5.2) | (df.tg / TG >= 1.7) | (df.ldl / CH >= 3.4) | (df.hdl / CH <= 1.0)
           | (b080 == 1) | (b100d == 1))
    obs = (df.tc.notna() & df.hdl.notna()) | b080.isin([1, 2])
    df["dyslip"] = np.where(pos, 1.0, np.where(obs, 0.0, np.nan))

    terms = ["x", "age60", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += lib.dummies(df, "marital", "married")
    terms += ["educ_gths"]
    terms += lib.dummies(df, "pir3", "low")
    terms += lib.dummies(df, "bmi3", "normal")
    terms += ["smk", "drink", "ast", "alt", "htn", "dm", "cvd", "dyslip"]
    df["w"] = lib.pooled_weight(df, "mec")
    dial = lib.raw(df, s("KIQ_U"), "KIQ025")
    dom = ((df.age >= 20) & (df.pregnant != 1) & df.scr.notna() & df.uacr.notna() & df.x.notna() & (dial != 1))
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "covariate coding": "age binary <60/>=60, PIR 3 groups, BMI 3 groups (reading_1)",
                "CKD": "single visit, ACR >= 30 or eGFR CKD-EPI 2009 (with race) < 60 (reading_1)",
                "HALP": "hemoglobin g/L x albumin g/L x lymphocytes 10^9/L / platelets 10^9/L",
                "domain": "age >= 20, RIDEXPRG = 1 excluded, Scr and ACR present, HALP present, KIQ025 = 1 (dialysis past 12 months) excluded",
                "race": "RIDRETH1 5 groups as written, ref non-Hispanic white",
                "PIR": "<1, 1-4 (1 and 4 in middle), >4, ref <1",
                "education": "binary: high school or less (DMDEDUC2 1-3) vs more than high school (4-5)",
                "marital": "6 categories DMDMARTL 1-6, ref married",
                "BMI": "<25, 25-<30, >=30, ref <25",
                "smoking": "yes/no, SMQ020 >= 100 cigarettes lifetime",
                "drinking": "yes/no: 2009-2016 ALQ101 (>= 12 drinks in any one year); 2017-2018 (ALQ101 absent) past-year days from ALQ121 category midpoints x ALQ130 > 12, never drank (ALQ111 = 2) = no",
                "hypertension": "core hypertension_any_140: SBP >= 140 or DBP >= 90 or BPQ020 = 1 or BPQ050A = 1",
                "DM": "HbA1c >= 6.5 or FPG >= 126 mg/dL or DIQ010 = 1 or DIQ070 = 1 or DIQ050 = 1; no OGTT (not stated)",
                "CVD": "MCQ160B/C/D/E, no stroke (as written)",
                "dyslipidemia": "TC >= 5.2, TG >= 1.7, LDL >= 3.4, HDL <= 1.0 mmol/L (mg/dL / 38.67 or 88.57), BPQ080 = 1, BPQ100D = 1; negative when TC and HDL measured or BPQ080 answered and no criterion met",
                "AST, ALT": "continuous U/L",
                "weighting": "pooled MEC weight: HALP and all model terms from MEC/interview; fasting lab only inside DM and dyslipidemia composites",
                "missing covariates": "paper used multiple imputation; here complete case (fit default)",
            },
            "notes": "b2 independent builder"}

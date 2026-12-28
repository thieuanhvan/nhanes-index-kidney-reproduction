"""M1 second builder (b2), e76d3d1271 (source withheld). CMI and CKD.
Spec: CMI per 1 unit, Model 3, NHANES 1999-2020 (P cycle), NHANES recommended weights. Sources: fulltext_txt/e76d3d1271.txt
Methods (population, CMI, CKD, variables, statistics), Table 1 (covariate presentation, CMI values in mg/dL units),
Table 2 footnote (Model 3 list).
"""
import numpy as np

REC_ID = "e76d3d1271"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010", "2011-2012",
          "2013-2014", "2015-2016", "2017-2020"]


def build(lib):
    df = lib.table(CYCLES)
    s = lambda b: lib.stems(b)
    # CMI = WHtR x TG/HDL-C with TG and HDL-C in mg/dL (Table 1: TG/HDL-C mean 2.89 from TG and HDL in mg/dl,
    # CMI 1.67 = 0.58 x 2.89; tertile cuts 0.8 and 1.7). lib.INDEX["CMI"] uses mmol/L, a different unit.
    whtr = df.waist / df.height.where(df.height > 0)
    df["x"] = whtr * df.tg / df.hdl.where(df.hdl > 0)
    egfr = df.egfr_ckdepi2009
    ok = df.uacr.notna() & egfr.notna()
    df["y"] = ((df.uacr >= 30) | (egfr < 60)).astype(float).where(ok)
    cancer = lib.raw(df, s("MCQ"), "MCQ220") == 1
    df["w"] = lib.pooled_weight(df, "fasting")
    dom = (df.age >= 20) & (df.pregnant != 1) & df.x.notna() & ok & ~cancer & (df.w > 0)
    # covariates: age, gender, race, smoke, drink, BMI, TC, LDL-C, hypertension, DM
    df["smoke_ever"] = (df.SMQ020 == 1).astype(float).where(df.SMQ020.isin([1, 2]))
    alq = lib.raw(df, s("ALQ"), ["ALQ101", "ALQ100", "ALD100", "ALQ111"])
    df["drink"] = (alq == 1).astype(float).where(alq.isin([1, 2]))
    df["obese"] = (df.bmi > 30).astype(float).where(df.bmi.notna())
    htn = (df.BPQ020 == 1) | (df.sbp >= 130) | (df.dbp >= 80)
    df["htn"] = htn.astype(float).where(htn | df.BPQ020.isin([1, 2]) | (df.sbp.notna() & df.dbp.notna()))
    dm = (df.DIQ010 == 1) | (df.glucose >= 126)
    df["dm"] = dm.astype(float).where(dm | df.DIQ010.isin([1, 2, 3]) | df.glucose.notna())
    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += ["smoke_ever", "drink", "obese", "tc", "ldl", "htn", "dm"]
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "exposure scale": "CMI per 1 unit (reading_1)",
                "CMI unit": "TG/HDL-C ratio in mg/dL as in the paper's Table 1 (not the mmol/L library index)",
                "albuminuria": "reading_1 'excretion of >= 30 mg albumin per day': NHANES has no timed urine; operationalised by the KDIGO equivalence AER 30 mg/24 h = ACR 30 mg/g, so UACR >= 30 mg/g (coincides with reading_2 in practice)",
                "eGFR": "CKD-EPI 2009 with race (equation not stated); single measurement",
                "age": "'above 20 years of age' read as >= 20 (abstract: >= 20)",
                "cancer": "MCQ220 == 1 excluded",
                "weight": "fasting subsample weight (TG and LDL-C), pooled 1999-2002 4-year and P-cycle rules; weight 0 excluded",
                "smoke": "smoked >= 100 cigarettes (SMQ020), binary as in Table 1",
                "drink": "had >= 12 drinks in any one year (ALQ101/ALQ100/ALD100); 2017-2020 ALQ111 ever drank (item changed)",
                "BMI": "Table 1 presents only obese (BMI > 30, Methods); coded as obese binary",
                "race": "RIDRETH1 5 groups (Table 1)",
                "hypertension": "BPQ020 diagnosis or SBP >= 130 or DBP >= 80 (as written; medication not included)",
                "DM": "DIQ010 == 1 or fasting glucose >= 126 mg/dL (as written)",
                "TC, LDL-C": "continuous mg/dL",
            },
            "notes": "b2 builder"}

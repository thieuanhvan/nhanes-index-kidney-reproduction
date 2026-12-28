"""M1 second builder (b2), 988df86a79 (DII and CKD, NHANES 2011-2018; source withheld).
Spec: DII per SD, CKD = eGFR < 60 or uACR >= 30, Model 3, no survey weighting reported.
Sources in fulltext_txt/988df86a79.txt: population lines 63-66, data collection 68-94 and 104, DII 107-119,
CKD 120-121, models 127-134, Table 1 192-374.
"""
import numpy as np

REC_ID = "988df86a79"
CYCLES = ["2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["dii"] = lib.DIET[REC_ID](df, reading=1)
    e = df.egfr_ckdepi2009
    df["y"] = ((df.uacr >= 30) | (e < 60)).astype(float).where(df.uacr.notna() & e.notna())

    # current smoking: SMQ040 1/2 among ever smokers vs never/former
    df["cur_smoke"] = np.where((df.SMQ020 == 1) & df.SMQ040.isin([1, 2]), 1.0,
                               np.where((df.SMQ020 == 2) | ((df.SMQ020 == 1) & (df.SMQ040 == 3)), 0.0, np.nan))
    # alcohol intake, drinks per day (Table 1 mean ~2.7): ALQ130 average drinks/day past 12 months; 777/999 missing
    a130 = lib.raw(df, s("ALQ"), "ALQ130")
    df["alc_dpd"] = a130.where(~a130.isin([777, 999]))
    # medications
    bpq020 = df.BPQ020
    b040a = lib.raw(df, s("BPQ"), "BPQ040A")
    b050a = lib.raw(df, s("BPQ"), "BPQ050A")
    df["antihtn"] = np.where(b050a == 1, 1.0, np.where((b050a == 2) | (b040a == 2) | (bpq020 == 2), 0.0, np.nan))
    b080 = lib.raw(df, s("BPQ"), "BPQ080")
    b090d = lib.raw(df, s("BPQ"), "BPQ090D")
    b100d = lib.raw(df, s("BPQ"), "BPQ100D")
    df["lipid_drug"] = np.where(b100d == 1, 1.0, np.where((b100d == 2) | (b090d == 2) | (b080 == 2), 0.0, np.nan))
    glu_drug = (df.DIQ050 == 1) | (df.DIQ070 == 1)
    df["glu_drug"] = np.where(glu_drug, 1.0, np.where(df.DIQ010.isin([1, 2, 3]), 0.0, np.nan))
    # diabetes: self-reported diagnosis or FPG >= 7.0 mmol/L (126 mg/dL) or glucose-lowering drugs
    pos = (df.DIQ010 == 1) | (df.glucose >= 126) | glu_drug
    df["dm"] = np.where(pos, 1.0, np.where(df.DIQ010.isin([1, 2, 3]) | df.glucose.notna(), 0.0, np.nan))

    dom = (df.age >= 18) & df.dii.notna() & df.uacr.notna() & e.notna()
    df["x"] = lib.sd_scale(df, "dii", dom)

    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += ["pir", "bmi", "sbp", "dbp", "cur_smoke", "alc_dpd", "glucose", "albumin_serum", "tg", "tc", "hdl", "ldl",
              "dm", "antihtn", "lipid_drug", "glu_drug"]
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": None,
            "readings": {
                "n_analytic": "19,317 (reading_1), for reference only",
                "DII": "lib.DIET reading 1: 28 named parameters, first-day recall (stated)",
                "exposure scale": "per SD, SD unweighted over the domain",
                "age": "age under 18 excluded -> age >= 18",
                "dietary questionnaire and blood sample": "covered by DII present (day-1 recall) and eGFR/uACR present",
                "eGFR": "CKD-EPI 2009 with race (version not stated)",
                "CKD": "eGFR < 60 or uACR >= 30",
                "weight": "none (no weighting reported)",
                "race": "RIDRETH1 5 groups (Table 1 lists 5 groups incl. 'other races')",
                "current smoking": "current smoker (SMQ040 every day/some days) vs never/former",
                "alcohol intake": "continuous drinks per day ALQ130 as recorded (Table 1 unit 'drinks per day'); "
                                  "not asked of non-drinkers, left missing (Table 1 mean ~2.7 implies no zeros)",
                "FPG": "fasting plasma glucose LBXGLU (fasting subsample)",
                "albumin": "serum albumin LBXSAL",
                "TG, TC, HDL, LDL": "TG and LDL fasting lipid file, TC total cholesterol file, HDL file",
                "diabetes mellitus": "DIQ010 = 1 or FPG >= 126 mg/dL or glucose-lowering drugs (stated definition)",
                "antihypertensive drugs": "BPQ050A = 1; 0 if BPQ050A = 2, BPQ040A = 2 or never told hypertension",
                "lipoprotein-lowering drugs": "BPQ100D = 1; 0 if BPQ100D = 2, BPQ090D = 2 or never told high cholesterol",
                "glucose-lowering drugs": "DIQ050 = 1 (insulin) or DIQ070 = 1 (pills); 0 otherwise when DIQ010 answered",
                "missing covariates": "not addressed: complete case",
            },
            "notes": "b2 builder, written blind to the first builder"}

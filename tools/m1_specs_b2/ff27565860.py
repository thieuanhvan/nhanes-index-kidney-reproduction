"""M1 second builder (b2), ff27565860 (source withheld). NHHR and DKD in diabetes.
Spec: NHHR per 1 unit, Model 3, NHANES 1999-2020 (P cycle), unweighted. Sources: fulltext_txt/ff27565860.txt
Exposure and outcome, Covariates, Statistical analysis, Table 1 (covariate rows), Table 2 footnote.
"""
import numpy as np

REC_ID = "ff27565860"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010", "2011-2012",
          "2013-2014", "2015-2016", "2017-2020"]


def _yn(v):
    return (v == 1).astype(float).where(v.isin([1, 2]))


def build(lib):
    df = lib.table(CYCLES)
    s = lambda b: lib.stems(b)
    df["x"] = lib.INDEX["NHHR"][0](df)
    egfr = df.egfr_ckdepi2009
    diab = df.diabetes_any == 1
    ok = df.uacr.notna() & egfr.notna()
    df["y"] = (diab & ((df.uacr >= 30) | (egfr < 60))).astype(float).where(ok)
    dom = (df.age >= 20) & diab & df.x.notna() & ok
    # covariates: race, gender, age, marital, education, BMI, PIR, hypertension, stroke, cancer, CHD,
    # hypercholesterolemia, liver disease, smoking
    marl = lib.raw(df, s("DEMO"), "DMDMARTL")
    marz = lib.raw(df, s("DEMO"), "DMDMARTZ")
    labs = {1: "married", 2: "widowed", 3: "divorced", 4: "separated", 5: "never", 6: "partner"}
    mar = marl.map(labs)
    mz = marz.map({1: "married", 2: "wid_div_sep", 3: "never"})
    df["marital"] = mar.where(mar.notna(), mz)
    df["educ5"] = df.educ_raw.map({1: "lt9", 2: "9to11", 3: "hs", 4: "somecollege", 5: "college"})
    b = df.bmi
    df["bmi_cat"] = np.select([b <= 25, b <= 30, b > 30], ["le25", "25to30", "gt30"], default="").astype(object)
    df.loc[b.isna(), "bmi_cat"] = np.nan
    p = df.pir
    df["pir_cat"] = np.select([p <= 1, p <= 3, p > 3], ["le1", "1to3", "gt3"], default="").astype(object)
    df.loc[p.isna(), "pir_cat"] = np.nan
    df["stroke"] = _yn(df.MCQ160F)
    df["chd"] = _yn(df.MCQ160C)
    df["cancer"] = _yn(lib.raw(df, s("MCQ"), "MCQ220"))
    df["hichol"] = _yn(lib.raw(df, s("BPQ"), "BPQ080"))
    df["liver"] = _yn(lib.raw(df, s("MCQ"), "MCQ160L"))
    terms = ["x"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += ["female", "age"]
    terms += lib.dummies(df, "marital", "married")
    terms += lib.dummies(df, "educ5", "lt9")
    terms += lib.dummies(df, "bmi_cat", "le25")
    terms += lib.dummies(df, "pir_cat", "le1")
    terms += ["dx_hypertension", "stroke", "cancer", "chd", "hichol", "liver"]
    terms += lib.dummies(df, "smoking", "never")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": None,
            "readings": {
                "estimate": "Table 2 Model 3 continuous NHHR per 1 unit (reading_1)",
                "covariates": "Covariates section list plus smoking status, no HDL-C or TC (reading_1)",
                "weighting": "unweighted (reading_1)",
                "diabetes": "self-report, FPG >= 126 mg/dL, HbA1c >= 6.5, insulin or oral agents (= diabetes_any)",
                "DKD": "diabetes and (UACR >= 30 or eGFR < 60); defined only when both present",
                "eGFR": "CKD-EPI 2009 with race (printed formula has no race term; brief rule 5 default applied)",
                "population": "criteria only in the Fig 1 image; age >= 20 (NHANES adult convention), diabetes, non-missing NHHR, UACR, eGFR; pregnancy and other flowchart exclusions not applied",
                "race": "RIDRETH1 5 groups (Table 1)",
                "marital": "6 categories as in Table 1 (DMDMARTL); P cycle DMDMARTZ 3 categories (married incl. partner, widowed/divorced/separated, never) kept as given",
                "education": "DMDEDUC2 5 categories (Table 1)",
                "BMI": "<= 25, 25-30, > 30 as written",
                "PIR": "<= 1, 1-3, > 3 as written",
                "medical history": "self-reported diagnoses: hypertension BPQ020, stroke MCQ160F, CHD MCQ160C, cancer MCQ220, hypercholesterolemia BPQ080, liver condition MCQ160L",
                "smoking": "never/former/current from SMQ020 and SMQ040",
            },
            "notes": "b2 builder"}

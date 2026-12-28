"""M1 second builder (b2), 8a9e8d47ec (source withheld).
Spec: WWI per 1 unit, albuminuria UACR >= 30 mg/g, Model II, hypertensive adults, NHANES 2005-2006 to 2017-2020 (P), unweighted.
Sources in fulltext_txt/8a9e8d47ec.txt: Study participants (line 13), Definitions and variables (line 20),
Table 1 (lines 55-109), Table 2 footnote (line 127).
"""
import numpy as np

REC_ID = "8a9e8d47ec"
CYCLES = ["2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2020"]


def _alcohol3(lib, df):
    """never / former / current. 2005-2016: never = ALQ101 2 and ALQ110 2 (< 12 drinks in lifetime);
    current = ALQ120Q > 0 (drank in past 12 months); former = >= 12 drinks lifetime and ALQ120Q = 0.
    2017-2020: never = ALQ111 2 (never had a drink); current = ALQ121 1-10; former = ALQ111 1 and ALQ121 0."""
    s = lib.stems("ALQ")
    a101 = lib.raw(df, s, "ALQ101"); a110 = lib.raw(df, s, "ALQ110")
    q120 = lib.raw(df, s, "ALQ120Q").where(lambda v: v <= 366)
    a111 = lib.raw(df, s, "ALQ111"); a121 = lib.raw(df, s, "ALQ121").where(lambda v: v <= 10)
    new = df.cycle == "2017-2020"
    never = np.where(new, a111 == 2, (a101 == 2) & (a110 == 2))
    ever = np.where(new, a111 == 1, (a101 == 1) | (a110 == 1))
    cur = np.where(new, a121 >= 1, q120 > 0)
    zero = np.where(new, a121 == 0, q120 == 0)
    out = np.select([never, ever & cur, ever & zero], ["never", "current", "former"], default="")
    return np.where(out == "", None, out)


def build(lib):
    df = lib.table(CYCLES)
    df["x"] = lib.INDEX["WWI"][0](df)
    df["y"] = (df.uacr >= 30).astype(float).where(df.uacr.notna())
    df["alcohol"] = _alcohol3(lib, df)
    df["alcohol"] = df["alcohol"].astype(object).where(df["alcohol"].notna(), np.nan)
    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += ["sbp", "dbp", "bmi", "hdl", "ldl", "tc", "crp_mgL", "hba1c", "glucose", "scr"]
    terms += lib.dummies(df, "smoking", "never")
    terms += lib.dummies(df, "alcohol", "never")
    dom = (df.age >= 20) & (df.hypertension_any_140 == 1) & df.x.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": None,
            "readings": {
                "main exposure": "WWI (spec reading_1), Model II per 1 unit",
                "albuminuria": "UACR >= 30 mg/g ('30 mg/g or higher')",
                "hypertension (population)": "self-reported diagnosis BPQ020, current antihypertensive medication BPQ050A, "
                                             "or mean SBP >= 140 or mean DBP >= 90 (hypertension_any_140)",
                "age": "not stated; age >= 20 (NHANES adult convention; Table 1 shows 3-level adult education DMDEDUC2 "
                       "for all 15360 with no missing category, which is asked only at 20+)",
                "survey weighting": "none: spec weight_variable null, EmpowerStats, Table 1 percentages are unweighted counts",
                "2017-2020": "pre-pandemic P files as one release",
                "race": "RIDRETH1 5 groups (Table 1), reference non-Hispanic white",
                "smoking": "never / former / current from SMQ020, SMQ040 (core coding)",
                "drinking": "never (< 12 drinks lifetime; 2017-2020: never had a drink) / former (none in past 12 months) "
                            "/ current (any in past 12 months), reference never",
                "continuous covariates": "SBP, DBP (mean of readings), BMI, HDL, LDL, TC, CRP, HbA1c, FPG, serum creatinine "
                                         "entered linearly in their NHANES units (unit choice does not change the WWI OR)",
                "CRP": "crp_mgL (CRP or hsCRP file); no CRP file exists for 2011-2014, those cycles drop under complete case",
                "LDL, FPG": "fasting-subsample variables as published (LBDLDL, LBXGLU); no extra fasting rule added",
                "exclusions": "only those stated (Figure 1 not available as text): hypertension, missing exposure/outcome; "
                              "complete case on covariates by the fit"},
            "notes": "b2 independent builder 10/12/2026. Table 1 CRP upper quartile is 2.63 in every column, which suggests "
                     "the authors imputed missing CRP; not reproduced (complete case per brief)."}

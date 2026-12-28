"""M1 second builder (b2), edaf91172c (source withheld). HRR and CKD.
Spec: HRR continuous per 1 unit, CKD (eGFR < 60 or UACR >= 30), Model 3 (14 covariates, Table 2 footnote), NHANES 2005-2018, weighted.
Sources in fulltext_txt/edaf91172c.txt: population line 12, CKD line 15, HRR line 18, covariates line 21, weights and models line 24,
sensitivity analysis line 38, Table 1 lines 69-115 ("No record" levels), Table 2 footnote line 125.
"""
import numpy as np
import pandas as pd

REC_ID = "edaf91172c"
CYCLES = ["2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def _cat(df, conds, labels):
    """Categorical column with an explicit 'no_record' level for missing (the paper keeps missing covariates in the main model)."""
    v = np.select(conds, labels, default="no_record")
    return pd.Series(v, index=df.index).astype(object)


def build(lib):
    df = lib.table(CYCLES)
    df["x"] = lib.INDEX["HRR"][0](df)
    df["y"] = df["ckd_2009"]

    # BMI normal / overweight / obese
    df["bmi_c"] = _cat(df, [df.bmi < 25, df.bmi < 30, df.bmi >= 30], ["normal", "over", "obese"])
    # race: Mexican American, non-Hispanic black, non-Hispanic white, others
    df["race"] = _cat(df, [df.RIDRETH1 == 1, df.RIDRETH1 == 4, df.RIDRETH1 == 3, df.RIDRETH1.isin([2, 5])],
                      ["mexican_american", "nh_black", "nh_white", "other"])
    df["educ"] = _cat(df, [df.educ3 == "lt_hs", df.educ3 == "hs_ged", df.educ3 == "gt_hs"], ["under_hs", "hs", "above_hs"])
    df["pir_c"] = _cat(df, [df.pir < 1, df.pir <= 3, df.pir > 3], ["lt1", "1to3", "gt3"])
    df["smoke"] = _cat(df, [df.SMQ020 == 1, df.SMQ020 == 2], ["yes", "no"])
    h = df["hypertension_any_130"]
    df["htn"] = _cat(df, [h == 1, h == 0], ["yes", "no"])
    # hypercholesterolemia: TC >= 240 mg/dL, told high cholesterol (BPQ080), or taking cholesterol medication (BPQ100D)
    bp = lib.stems("BPQ")
    b080 = lib.raw(df, bp, "BPQ080")
    b100 = lib.raw(df, bp, "BPQ100D")
    pos = (df.tc >= 240) | (b080 == 1) | (b100 == 1)
    obs = df.tc.notna() | b080.isin([1, 2]) | b100.isin([1, 2])
    df["hchol"] = _cat(df, [pos, obs], ["yes", "no"])
    c = df["cvd_history"]
    df["cvd"] = _cat(df, [c == 1, c == 0], ["yes", "no"])
    # diabetes: diagnosis, HbA1c > 6.5, random serum glucose >= 11.1 mmol/L, diabetes medication or insulin
    pos = ((df.DIQ010 == 1) | (df.hba1c > 6.5) | (df.glucose_serum * 0.0555 >= 11.1) | (df.DIQ050 == 1) | (df.DIQ070 == 1))
    obs = df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose_serum.notna()
    df["dm"] = _cat(df, [pos, obs], ["yes", "no"])

    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "bmi_c", "normal")
    terms += lib.dummies(df, "race", "nh_white")
    terms += lib.dummies(df, "educ", "under_hs")
    terms += lib.dummies(df, "pir_c", "lt1")
    terms += lib.dummies(df, "smoke", "no")
    terms += lib.dummies(df, "htn", "no")
    terms += lib.dummies(df, "hchol", "no")
    terms += lib.dummies(df, "cvd", "no")
    terms += lib.dummies(df, "dm", "no")
    terms += ["bun", "alt", "ast"]

    df["w"] = lib.pooled_weight(df, "mec")
    dom = ((df.age >= 20) & df.scr.notna() & df.u_cr.notna() & df.u_alb.notna() & df.hgb.notna() & df.rdw.notna()
           & df.x.notna() & df.y.notna())
    # post-run technical fix 1: drop a dummy that is constant in the domain (dm 'no_record' level is empty)
    terms = [t for t in terms if df.loc[dom, t].nunique() > 1]
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "scale": "OR per 1-unit HRR, continuous (reading_1)",
                "covariate list": "the 14 variables of the Table 2 footnote (reading_1)",
                "eGFR equation": "CKD-EPI 2009 with race (version not stated)",
                "CKD": "eGFR < 60 or UACR >= 30",
                "missing covariates": "categorical covariates keep missing as a 'no_record' level: Table 1 shows 'No record' levels and the sensitivity analysis is the one that excludes missing covariates, so the main model did not; continuous age, BUN, ALT, AST complete-case",
                "age": "continuous (Table 1 <50/>50 read as descriptive)",
                "BMI": "normal < 25, overweight 25-29.9, obese >= 30",
                "race": "4 groups as Table 1: Mexican American, NH black, NH white, others (other Hispanic + other/multi)",
                "education": "under high school / high school / above high school (DMDEDUC2)",
                "PIR": "< 1, 1-3, > 3 (1 and 3 in the middle group)",
                "smoking": ">= 100 cigarettes lifetime (SMQ020) yes/no",
                "hypertension": "diagnosis, average BP >= 130/80, or medication (hypertension_any_130)",
                "hypercholesterolemia": "not defined in the paper; NHANES convention TC >= 240 mg/dL or told high cholesterol (BPQ080) or cholesterol medication (BPQ100D)",
                "CVD": "CHF, CHD, angina, heart attack or stroke (MCQ160B-F)",
                "diabetes": "DIQ010 == 1, HbA1c > 6.5 (strict, as written), random serum glucose x 0.0555 >= 11.1 mmol/L, DIQ050 or DIQ070 == 1",
                "BUN, ALT, AST": "continuous as measured (mg/dL, U/L)",
                "weights": "MEC weights pooled over 7 cycles (CBC, urine and biochemistry are MEC components)"},
            "notes": ("second independent builder (b2), written before first execution. Post-run fix 1 (technical): the term "
                      "dm__no_record was constant (no missing diabetes status in the domain) and is dropped by a constant-term filter")}

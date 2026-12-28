"""M1 second builder (b2), ac96396902 (source withheld). ALBI and CKD alone.
Spec: ALBI per 1 unit, CKD = UACR >= 30 or eGFR < 60, sensitivity model (Results text line of Supplementary Table 2), NHANES 2011-2018, weighted.
Sources in fulltext_txt/ac96396902.txt: sections Study participants, Definition of ALBI, Diagnosis of CVD and CKD, Covariates, Statistical analysis, Sensitivity analysis; Table 1 lines 96-145.
"""
import numpy as np
import pandas as pd

REC_ID = "ac96396902"
CYCLES = ["2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    a = lib.stems("ALQ")
    df["x"] = lib.INDEX["ALBI"][0](df)
    df["y"] = ((df.uacr >= 30) | (df.egfr_ckdepi2009 < 60)).astype(float).where(df.uacr.notna() & df.egfr_ckdepi2009.notna())

    df["educ5"] = df.educ_raw.map({1: "1_lt9", 2: "2_9to11", 3: "3_hs", 4: "4_some_college", 5: "5_college"}).astype(object)
    # drinking: nondrinker = no to 12 drinks in any one year and no to 12 drinks in lifetime
    a101, a110 = lib.raw(df, a, "ALQ101"), lib.raw(df, a, "ALQ110")
    drink = _flag(df, (a101 == 1) | (a110 == 1), (a101 == 2) & (a110 == 2))
    a111 = lib.raw(df, a, "ALQ111")
    drink_j = _flag(df, a111 == 1, a111 == 2)
    df["drinker"] = drink.where(df.cycle != "2017-2018", drink_j)
    df["smoker"] = _flag(df, df.SMQ020 == 1, df.SMQ020.isin([1, 2]))

    terms = ["x", "female", "age"]
    terms += lib.dummies(df, "race1", "mexican_american")
    terms += lib.dummies(df, "educ5", "1_lt9")
    terms += ["pir", "bmi", "drinker", "smoker", "dx_hypertension"]

    df["w"] = lib.pooled_weight(df, "mec")
    dom = (df.age >= 20) & df.cvd_history.notna() & df.y.notna() & df.x.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "outcome of the main estimate": "CKD alone, per 1 unit ALBI (reading_1)",
                "diabetes in the adjustment set": "not included (reading_1)",
                "inflection point": "none for CKD alone (reading_1)",
                "adults": "age >= 20 (limit not stated; the education item covers 20 and over)",
                "incomplete CVD information": "excluded: no yes among MCQ160B-F and at least one item unanswered",
                "incomplete CKD information": "excluded: UACR or eGFR missing",
                "eGFR equation": "CKD-EPI 2009 with race (version not stated)",
                "education": "5 levels as in Table 1",
                "race": "RIDRETH1, 5 groups as in Table 1",
                "PIR, BMI, age": "continuous as in Table 1",
                "drinking": "2011-2016: nondrinker = ALQ101 no and ALQ110 no, drinker = yes to either; 2017-2018: ALQ111 ever had a drink (12-drink items not asked)",
                "smoking": "100 cigarettes in lifetime (SMQ020), the text definition; the 19 % in Table 1 looks like current smoking, the text is followed",
                "hypertension": "self-report BPQ020",
                "weights": "MEC weights WTMEC2YR / 4 (variable not named)"},
            "notes": "second independent builder (b2), written before first execution; no imputation stated by the paper"}

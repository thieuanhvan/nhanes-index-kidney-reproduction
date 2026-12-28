"""M1 second builder (b2), f1ad3fb0ff (source withheld). TyG index and albuminuria.
Spec: TyG per 1 unit, UACR > 30 mg/g, Model 3, NHANES 2011-2018, fasting subsample weights.
"""
import numpy as np
import pandas as pd

REC_ID = "f1ad3fb0ff"
CYCLES = ["2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["TyG"][0](df).replace([np.inf, -np.inf], np.nan)
    df["y"] = (df.uacr > 30).astype(float).where(df.uacr.notna())

    # physical activity: vigorous / moderate / less than moderate, recreational items
    vig, mod = lib.raw(df, s("PAQ"), "PAQ650"), lib.raw(df, s("PAQ"), "PAQ665")
    pa = np.select([vig == 1, (vig == 2) & (mod == 1), (vig == 2) & (mod == 2)], ["vigorous", "moderate", "less"], default="")
    df["pa"] = pd.Series(pa, index=df.index).replace("", np.nan).astype(object)

    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "race1", "mexican_american")
    terms += lib.dummies(df, "smoking", "never")
    terms += lib.dummies(df, "pa", "vigorous")
    terms += ["dx_hypertension", "dx_diabetes", "cvd_history", "bmi", "scr", "egfr_ckdepi2009"]

    df["w"] = lib.pooled_weight(df, "fasting")
    dom = (df.age > 20) & df.x.notna() & df.uacr.notna() & df.egfr_ckdepi2009.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "estimate": "Model 3, continuous TyG per 1 unit (reading_1)",
                "albuminuria threshold": "UACR > 30 mg/g (reading_1)",
                "age limit": "'older than 20 years' read literally: RIDAGEYR > 20",
                "exclusions": "only those in the text: complete TyG, UACR, eGFR, fasting subsample; pregnancy is not mentioned, so not excluded",
                "diabetes, hypertension": "definitions not stated in the text; self-reported diagnosis (DIQ010 == 1, BPQ020 == 1), in line with the paper's Table 1 shares (9.88 % and 32.55 %)",
                "physical activity": "vigorous / moderate / less than moderate from the recreational items PAQ650 and PAQ665 (items not stated; Table 1 share of vigorous 22.85 % points to leisure activity)",
                "cardiovascular disease": "any of MCQ160B-F (heart failure, CHD, angina, heart attack, stroke)",
                "BMI, Scr, eGFR": "continuous, as displayed in the paper's Table 6",
                "race": "RIDRETH1 5 groups, reference Mexican American (Table 6)",
                "eGFR equation": "CKD-EPI 2009 with race (version not stated, race named in the text)",
                "weights": "WTSAF2YR / 4"},
            "notes": "second independent builder (b2), written before first execution"}

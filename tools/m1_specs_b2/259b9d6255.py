"""M1 second builder (b2), 259b9d6255 (source withheld). WWI and CKD in hyperuricemia.
Spec: WWI Q4 vs Q1, CKD = eGFR < 60 or UACR >= 30, Model 3, NHANES 2007-2018, weighted (weight not named).
Sources in fulltext_txt/259b9d6255.txt: sections Study population, WWI, Hyperuricemia and CKD, Covariates, Statistical analysis; Tables 1 and 2 (lines 96-145).
"""
import numpy as np
import pandas as pd

REC_ID = "259b9d6255"
CYCLES = ["2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["wwi"] = lib.INDEX["WWI"][0](df).round(2)
    pos = (df.uacr >= 30) | (df.egfr_ckdepi2009 < 60)
    df["y"] = _flag(df, pos, df.uacr.notna() | df.egfr_ckdepi2009.notna())

    hyperuric = ((df.female == 0) & (df.uric_acid > 7)) | ((df.female == 1) & (df.uric_acid > 6))
    ult_known = lib.raw(df, s("RXQ_RX"), "RXDUSE").isin([1, 2])
    dom = (df.age >= 20) & hyperuric & df.waist.notna() & df.weight.notna() & ult_known

    df["age_c"] = pd.Series(np.select([df.age >= 65, df.age >= 40, df.age >= 20], ["3_older", "2_middle", "1_young"], default=""),
                            index=df.index).replace("", np.nan).astype(object)
    df["smoker"] = _flag(df, df.SMQ020 == 1, df.SMQ020.isin([1, 2]))
    df["htn_cov"] = df["hypertension_any_130"]
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    pos = (df.DIQ010 == 1) | (df.DIQ050 == 1) | (pills == 1) | (df.hba1c > 6.5) | (df.glucose > 126)
    df["dm_cov"] = _flag(df, pos, df.DIQ010.isin([1, 2, 3]) | df.hba1c.notna() | df.glucose.notna())
    b80, b100 = lib.raw(df, s("BPQ"), "BPQ080"), lib.raw(df, s("BPQ"), "BPQ100D")
    hdl_low = ((df.female == 0) & (df.hdl < 40)) | ((df.female == 1) & (df.hdl < 50))
    pos = (b80 == 1) | (b100 == 1) | (df.tc >= 240) | hdl_low | (df.ldl >= 160) | (df.tg >= 150)
    df["lipid_cov"] = _flag(df, pos, b80.isin([1, 2]) | df.tc.notna() | df.hdl.notna())
    df["phosphorus"] = lib.raw(df, s("BIOPRO"), "LBXSPH")

    q, cuts = lib.quantile_dummies(df, "wwi", dom, k=4)
    terms = list(q)
    terms += lib.dummies(df, "age_c", "1_young")
    terms += ["female"]
    terms += lib.dummies(df, "race1", "mexican_american")
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += ["pir", "smoker", "htn_cov", "dm_cov", "lipid_cov", "calcium", "phosphorus"]

    df["w"] = lib.pooled_weight(df, "mec")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "wwi_q4", "weight": "w",
            "readings": {
                "category or continuous estimate": "Model 3 Q4 vs Q1 (reading_1)",
                "UACR threshold": ">= 30 mg/g (reading_1)",
                "WWI rounding": "rounded to two decimals, as the paper states",
                "quartiles": "unweighted quartiles on the analytic population; the paper does not state weighted cuts",
                "hyperuricemia": "uric acid above 7 mg/dL men, above 6 mg/dL women (strict, as written)",
                "missing urate-lowering medication use": "RXQ_RX prescription use item (RXDUSE) not answered yes or no, excluded",
                "outcome with one marker missing": "the paper lists no exclusion for missing eGFR or UACR and all 5330 are classified in Table 1, so CKD = any observed marker positive, 0 if none positive and at least one observed",
                "eGFR equation": "CKD-EPI 2009 with race (version not stated)",
                "age": "3 categories as defined in the Covariates section (20-39, 40-64, 65 and over)",
                "PIR": "continuous; Table 1 shows low, middle and high income but no cut points are given",
                "race": "RIDRETH1, 5 groups as in the Covariates section",
                "smoking": "SMQ020 yes/no",
                "blood pressure": "BPQ020, BPQ050A, mean SBP >= 130 or DBP >= 80 (yes/no)",
                "blood glucose": "DIQ010, insulin, oral drugs (DIQ070, DID070 in 2007-2008), HbA1c > 6.5, FPG > 126 (strict, as written); unmeasured fasting glucose does not make it missing",
                "blood lipid": "BPQ080, BPQ100D, TC >= 240, HDL < 40 men / < 50 women, LDL >= 160, TG >= 150; unmeasured fasting lipids do not make it missing",
                "calcium and phosphorus": "continuous, mg/dL",
                "weights": "MEC weights WTMEC2YR / 6 (not named; the analytic sample is the full MEC sample)"},
            "notes": "second independent builder (b2), written before first execution; no imputation stated by the paper"}

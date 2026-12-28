"""M1 second builder (b2), 9cd1df095e (NHR and albuminuria, NHANES 2017-March 2020; source withheld).
Spec: NHR per 1 unit, albuminuria ACR > 30 mg/g, Model 3 (Table 2 footnote list), survey weighted.
Sources in fulltext_txt/9cd1df095e.txt: population line 16, exposure/outcome lines 19-20, covariates line 23,
statistics and imputation line 26, Table 1 categories lines 83-137, Table 2 footnote line 149.
"""
import numpy as np
import pandas as pd

REC_ID = "9cd1df095e"
CYCLES = ["2017-2020"]


def _impute(df, cols, dom, categorical):
    """Paper: continuous covariates missing -> median, categorical -> most frequent category (computed on the domain)."""
    for c in cols:
        v = df.loc[dom, c].dropna()
        if len(v) == 0:
            continue
        fill = v.mode().iloc[0] if categorical else v.median()
        df.loc[dom & df[c].isna(), c] = fill


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["NHR"][0](df).replace([np.inf, -np.inf], np.nan)
    df["y"] = (df.uacr > 30).astype(float).where(df.uacr.notna())

    # marital status (Table 1: Marriage yes/no). P_DEMO has DMDMARTZ: 1 married/living with partner, 2 widowed/
    # divorced/separated, 3 never married; 77/99 missing
    mar = lib.raw(df, s("DEMO"), ["DMDMARTL", "DMDMARTZ"])
    df["married"] = (mar == 1).astype(float).where(mar.isin([1, 2, 3]))
    # smoking status (Table 1: yes/no): smoked at least 100 cigarettes in life (SMQ020)
    df["smoke_yes"] = (df.SMQ020 == 1).astype(float).where(df.SMQ020.isin([1, 2]))
    # alcohol consumption (Table 1: yes/no): ALQ151 ever 4/5 or more drinks every day; ALQ111 = 2 (never a drink) -> no
    a111 = lib.raw(df, s("ALQ"), "ALQ111")
    a151 = lib.raw(df, s("ALQ"), "ALQ151")
    df["alcohol_yes"] = np.where(a151 == 1, 1.0, np.where((a151 == 2) | (a111 == 2), 0.0, np.nan))
    # physical activity status (Table 1: 'Moderate work activity' yes/no): PAQ620
    p620 = lib.raw(df, s("PAQ"), "PAQ620")
    df["pa_mod_work"] = (p620 == 1).astype(float).where(p620.isin([1, 2]))
    # history of hyperlipidemia: doctor told high cholesterol (BPQ080)
    b080 = lib.raw(df, s("BPQ"), "BPQ080")
    df["hyperlip"] = (b080 == 1).astype(float).where(b080.isin([1, 2]))
    # kidney stones: KIQ026
    k026 = lib.raw(df, s("KIQ_U"), "KIQ026")
    df["kstone"] = (k026 == 1).astype(float).where(k026.isin([1, 2]))

    dom = (df.age >= 20) & df.x.notna() & df.y.notna()

    cont = ["age", "pir", "sbp", "dbp", "scr", "bun", "uric_acid", "glucose", "hba1c", "tg", "ldl",
            "egfr_ckdepi2009", "bmi"]
    cat = ["female", "race1", "educ3", "pa_mod_work", "married", "alcohol_yes", "smoke_yes",
           "dx_diabetes", "dx_hypertension", "hyperlip", "kstone"]
    _impute(df, cont, dom, categorical=False)
    _impute(df, cat, dom, categorical=True)

    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += ["pir"]
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += ["pa_mod_work", "married", "alcohol_yes", "smoke_yes", "sbp", "dbp", "scr", "bun", "uric_acid",
              "glucose", "hba1c", "tg", "ldl", "egfr_ckdepi2009", "bmi", "dx_diabetes", "dx_hypertension",
              "hyperlip", "kstone"]
    df["w"] = lib.pooled_weight(df, "mec")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "Model 3 covariates": "Table 2 footnote list incl. serum creatinine (reading_1)",
                "weight": "unnamed survey weights (reading_1); kind MEC (WTMECPRP): the analysed sample is the whole MEC "
                          "sample of n 7772 because missing covariates (incl. fasting glucose) are imputed, so no "
                          "fasting subsample restriction",
                "age": "aged <20 excluded -> age >= 20",
                "albuminuria": "ACR > 30 mg/g (stated)",
                "NHR": "neutrophil 10^3/uL / HDL mmol/L (HDL mg/dL / 38.67)",
                "missing covariates": "imputed as stated: median (continuous), most frequent category (categorical), "
                                      "computed unweighted on the domain; exposure and outcome not imputed",
                "eGFR covariate": "CKD-EPI 2009 with race (version not stated)",
                "race": "RIDRETH1 5 groups (Table 1)",
                "education": "3 levels less than HS / HS / more than HS (Table 1)",
                "marital status": "married or living with partner (DMDMARTZ = 1) vs other (Table 1 yes/no)",
                "smoking status": "ever smoked 100 cigarettes (SMQ020) yes/no (Table 1 yes/no)",
                "alcohol consumption": "ALQ151 (ever 4/5+ drinks every day) yes; no if ALQ151 = 2 or never drank "
                                       "(ALQ111 = 2); Table 1 yes/no",
                "physical activity status": "moderate work activity PAQ620 yes/no (Table 1 row label)",
                "diabetes, hypertension": "self-reported doctor diagnosis DIQ010 = 1, BPQ020 = 1 ('history of')",
                "hyperlipidemia": "self-reported doctor told high cholesterol BPQ080 = 1 ('history of')",
                "kidney stones": "KIQ026 = 1",
                "triglycerides, LDL": "fasting lipid file (LBXTR, LBDLDL)",
            },
            "notes": "b2 builder, written blind to the first builder"}

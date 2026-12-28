"""M1 second builder (b2), e1d9d038bb (source withheld). UHR and DKD in T2DM.
Spec: ln-UHR quartiles, Q4 vs Q1, Model 3, NHANES 2009-2018, WTMEC2YR/5. Sources: fulltext_txt/e1d9d038bb.txt
section 2.1 (weights), 2.2 (exclusions), 2.3 (UHR, diabetes, DKD, eGFR without race), 2.5 and Table 2 footnote (models),
Table 1 (covariate presentation).
"""
import numpy as np

REC_ID = "e1d9d038bb"
CYCLES = ["2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def _cat(df, conds, labels, known):
    out = np.select(conds, labels, default="").astype(object)
    out[~np.asarray(known, bool)] = np.nan
    return out


def build(lib):
    df = lib.table(CYCLES)
    s = lambda b: lib.stems(b)
    # exposure: UHR = UA (mg/dL) / HDL-C (mg/dL) x 100, natural log; quartiles on ln-UHR (same groups as on UHR)
    uhr = lib.INDEX["UHR_x100"][0](df)
    df["lnuhr"] = np.log(uhr.where(uhr > 0))
    # eGFR: CKD-EPI 2009, race multiplier not applied (paper section 2.3)
    df["egfr_norace"] = lib.nc.egfr_ckdepi2009(df.scr, df.age, df.female == 1, np.zeros(len(df), bool))
    df["egfr_norace"] = df.egfr_norace.where(df.scr.notna() & df.age.notna() & df.female.notna())
    # diabetes: diagnosis, FPG >= 7.0 mmol/L, HbA1c >= 6.5, diabetes pills, insulin (= diabetes_any)
    diab = df.diabetes_any == 1
    ok = df.uacr.notna() & df.egfr_norace.notna()
    df["y"] = (diab & ((df.uacr >= 30) | (df.egfr_norace < 60))).astype(float).where(ok)
    cancer = lib.raw(df, s("MCQ"), "MCQ220") == 1
    dom = ((df.age >= 20) & (df.pregnant != 1) & df.lnuhr.notna() & ok & ~cancer & diab)
    q, cuts = lib.quantile_dummies(df, "lnuhr", dom, k=4, prefix="x_q")
    # covariates (Model 3): gender, race, education, smoke, age, PIR, BMI, HbA1c, drinking, hypertension
    df["age60"] = (df.age >= 60).astype(float).where(df.age.notna())
    df["pir_cat"] = _cat(df, [df.pir < 1.3, df.pir < 3.5, df.pir >= 3.5], ["lt1.3", "1.3to3.5", "ge3.5"], df.pir.notna())
    df["bmi_cat"] = _cat(df, [df.bmi < 25, df.bmi < 30, df.bmi >= 30], ["lt25", "25to30", "ge30"], df.bmi.notna())
    df["hba1c7"] = (df.hba1c >= 7).astype(float).where(df.hba1c.notna())
    df["smoke_ever"] = (df.SMQ020 == 1).astype(float).where(df.SMQ020.isin([1, 2]))
    # drinking: Table 1 gives a mean, read as average drinks per day past 12 months (ALQ130), 0 for non-drinkers
    a130 = lib.raw(df, s("ALQ"), "ALQ130")
    a130 = a130.where(a130 < 777)
    nond = ((lib.raw(df, s("ALQ"), "ALQ110") == 2) | (lib.raw(df, s("ALQ"), "ALQ120Q") == 0)
            | (lib.raw(df, s("ALQ"), "ALQ111") == 2) | (lib.raw(df, s("ALQ"), "ALQ121") == 0))
    df["drink"] = a130.where(~nond, 0.0)
    terms = q + ["female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += ["smoke_ever", "age60"]
    terms += lib.dummies(df, "pir_cat", "lt1.3")
    terms += lib.dummies(df, "bmi_cat", "lt25")
    terms += ["hba1c7", "drink", "dx_hypertension"]
    df["w"] = lib.pooled_weight(df, "mec")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x_q4", "weight": "w",
            "readings": {
                "model": "Model 3 Q4 vs Q1 (reading_1)",
                "exposure scale": "ln-UHR quartiles, unweighted cut on domain, Q4 vs Q1 (reading_1)",
                "diabetes / T2DM": "diagnosis, FPG >= 126 mg/dL, HbA1c >= 6.5, DIQ070 pills, DIQ050 insulin (diabetes_any); no type 1 exclusion definable",
                "DKD": "diabetes and (UACR >= 30 or eGFR < 60); outcome defined only when both UACR and eGFR present (paper excluded missing UACR and eGFR)",
                "eGFR": "CKD-EPI 2009 without race multiplier, as stated",
                "cancer": "MCQ220 == 1 excluded; missing MCQ220 kept",
                "covariate coding": "methods give no categories; covariates coded as presented in Table 1 and subgroups: age >= 60 binary, PIR <1.3/1.3-<3.5/>=3.5, BMI <25/25-<30/>=30, HbA1c >= 7 binary, smoking = smoked >= 100 cigarettes (SMQ020), education 3 levels, race RIDRETH1 5 groups",
                "drinking": "Table 1 reports a mean (1.91 vs 1.71): ALQ130 average drinks per day, 0 for never drinkers or no drinks in past year (ALQ110 == 2, ALQ120Q == 0, ALQ111 == 2, ALQ121 == 0)",
                "hypertension": "self-reported diagnosis BPQ020 (definition not given)",
                "weight": "MEC weight pooled over 5 cycles (WTMEC2YR/5)",
            },
            "notes": f"b2 builder. ln-UHR quartile cuts {[round(c, 3) for c in cuts]}."}

"""M1 second builder (b2), cf0849f17f (SII and DKD in T2DM, NHANES 2011-2018; source withheld).
Spec: SII >= 445.21 vs < 445.21 (fixed ROC cut point), DKD = ACR >= 30 and/or eGFR < 60 in T2DM, Model 3 (Table 2
footnote list), weighted.
Sources in fulltext_txt/cf0849f17f.txt: population lines 246-252, SII 254-258, diabetes and DKD 260-267,
other definitions 268-297, covariates 298-313, statistics and imputation 315-354, Table 1 432-670, Table 2 671-700,
anti-inflammation drug list 210-216.
"""
import numpy as np
import pandas as pd

REC_ID = "cf0849f17f"
CYCLES = ["2011-2012", "2013-2014", "2015-2016", "2017-2018"]
CUT = 445.21
ANTI_INFL = r"METFORMIN|PRIL\b|SARTAN|GLIFLOZIN|GLIPTIN|GLUTIDE|EXENATIDE|FINERENONE"


def _flag_any(conds, observed):
    """1 if any condition true; 0 if none true and at least one input observed; else NaN."""
    hit = pd.concat(conds, axis=1).fillna(False).any(axis=1)
    obs = pd.concat(observed, axis=1).any(axis=1)
    return pd.Series(np.where(hit, 1.0, np.where(obs, 0.0, np.nan)), index=hit.index)


def _impute(df, cols, dom, categorical):
    """Paper: missing values filled with the mode (categorical) or the median (continuous), on the domain rows."""
    for c in cols:
        v = df.loc[dom, c].dropna()
        if len(v) == 0:
            continue
        fill = v.mode().iloc[0] if categorical else v.median()
        df.loc[dom & df[c].isna(), c] = fill


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["sii"] = lib.INDEX["SII"][0](df).replace([np.inf, -np.inf], np.nan)
    df["x_high"] = (df.sii >= CUT).astype(float).where(df.sii.notna())
    e = df.egfr_ckdepi2009
    df["y"] = ((df.uacr >= 30) | (e < 60)).astype(float).where(df.uacr.notna() & e.notna())

    fem = df.female == 1
    bpq020 = df.BPQ020
    bpq050a = lib.raw(df, s("BPQ"), "BPQ050A")
    bpq080 = lib.raw(df, s("BPQ"), "BPQ080")
    diq050 = df.DIQ050
    diq070 = df.DIQ070
    tc, tg, ldl, hdl = df.tc_serum, df.tg_serum, df.ldl, df.hdl

    # hypertension: SBP >= 140 and/or DBP >= 90 or prior physician diagnosis
    df["htn"] = _flag_any([df.sbp >= 140, df.dbp >= 90, bpq020 == 1],
                          [df.sbp.notna() & df.dbp.notna(), bpq020.isin([1, 2])])
    # hyperlipidemia: TC >= 240, TG >= 200, LDL >= 160, HDL < 40 mg/dL, or physician diagnosis (BPQ080)
    df["hyperlip"] = _flag_any([tc >= 240, tg >= 200, ldl >= 160, hdl < 40, bpq080 == 1],
                               [tc.notna(), tg.notna(), ldl.notna(), hdl.notna(), bpq080.isin([1, 2])])
    # MetS, NCEP ATP III (revised): >= 3 of waist > 102/88 cm, TG >= 150, HDL < 40/50, BP >= 130/85 or treatment,
    # fasting glucose >= 100 or glucose-lowering treatment; diabetes not excluded
    comps = {
        "waist": ((df.waist > np.where(fem, 88, 102)).astype(float)).where(df.waist.notna() & df.female.notna()),
        "tg": (tg >= 150).astype(float).where(tg.notna()),
        "hdl": ((hdl < np.where(fem, 50, 40)).astype(float)).where(hdl.notna() & df.female.notna()),
        "bp": _flag_any([df.sbp >= 130, df.dbp >= 85, bpq050a == 1],
                        [df.sbp.notna() & df.dbp.notna(), bpq050a.isin([1, 2])]),
        "glu": _flag_any([df.glucose >= 100, diq050 == 1, diq070 == 1],
                         [df.glucose.notna()]),
    }
    C = pd.DataFrame(comps)
    met = (C == 1).sum(axis=1)
    unk = C.isna().sum(axis=1)
    df["mets"] = np.where(met >= 3, 1.0, np.where(met + unk < 3, 0.0, np.nan))
    # drugs (RXQ_RX prescription names)
    df["anti_infl"] = lib.rx_any(df, ANTI_INFL)
    df["metformin"] = lib.rx_any(df, r"METFORMIN")
    df["insulin_use"] = (diq050 == 1).astype(float).where(diq050.isin([1, 2]))
    # ASCVD: CHD, angina, heart attack, stroke; CHF: congestive heart failure
    ascvd_cols = ["MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"]
    df["ascvd"] = _flag_any([df[c] == 1 for c in ascvd_cols], [df[ascvd_cols].isin([1, 2]).all(axis=1)])
    df["chf"] = (df.MCQ160B == 1).astype(float).where(df.MCQ160B.isin([1, 2]))

    dom = ((df.age >= 18) & (df.diabetes_any == 1) & (df.pregnant != 1) & df.sii.notna()
           & df.uacr.notna() & e.notna())

    cont = ["age", "pir", "bmi", "sbp", "dbp", "hba1c", "scr", "bun", "uric_acid", "egfr_ckdepi2009",
            "tc_serum", "tg_serum", "alt", "ast"]
    cat = ["female", "race1", "educ3", "smoking", "htn", "hyperlip", "mets", "anti_infl", "metformin",
           "insulin_use", "ascvd", "chf"]
    _impute(df, cont, dom, categorical=False)
    _impute(df, cat, dom, categorical=True)

    terms = ["x_high", "age", "female", "pir"]
    terms += lib.dummies(df, "race1", "mexican_american")
    terms += lib.dummies(df, "educ3", "gt_hs")
    terms += lib.dummies(df, "smoking", "former")
    terms += ["htn", "hyperlip", "mets", "anti_infl", "metformin", "insulin_use", "bmi", "sbp", "dbp", "hba1c",
              "scr", "bun", "uric_acid", "egfr_ckdepi2009", "tc_serum", "tg_serum", "alt", "ast", "ascvd", "chf"]
    df["w"] = lib.pooled_weight(df, "mec")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x_high", "weight": "w",
            "readings": {
                "Model 3 covariates": "Table 2 footnote list incl. BMI, serum creatinine, eGFR (reading_1)",
                "exposure": "SII >= 445.21 vs < 445.21 (fixed cut point as written)",
                "SII": "platelets x neutrophils / lymphocytes (10^3 cells/uL)",
                "T2DM": "diagnosis DIQ010 = 1, FPG >= 7.0 mmol/L, HbA1c >= 6.5 % or diabetes drugs (insulin/pills): "
                        "diabetes_any; no type 1 exclusion stated",
                "age, pregnancy": "age >= 18, RIDEXPRG = 1 excluded",
                "eGFR": "CKD-EPI 2009 with race (version not stated)",
                "DKD": "ACR >= 30 or eGFR < 60",
                "weight": "weighted per NHANES recommendations, variable not named; kind MEC: missing covariates "
                          "(incl. fasting glucose based items) are imputed, so the analysed sample is the MEC sample",
                "missing covariates": "imputed as stated: mode (categorical) and median (continuous), unweighted, on the "
                                      "domain; derived flags built before imputation; exposure/outcome not imputed",
                "hypertension": "SBP >= 140 and/or DBP >= 90 (mean of readings) or BPQ020 = 1; no medication criterion",
                "hyperlipidemia": "any of TC >= 240, TG >= 200, LDL >= 160, HDL < 40 mg/dL ('and' read as 'or') or "
                                  "BPQ080 = 1",
                "TC, TG": "standard biochemistry profile (LBXSCH, LBXSTR): listed in 'the biochemical profile'",
                "MetS": "revised NCEP ATP III: waist > 102/88 cm, TG >= 150, HDL < 40/50, BP >= 130/85 or BPQ050A = 1, "
                        "FG >= 100 or DIQ050/DIQ070 = 1; >= 3 of 5; unknown when undecidable",
                "anti-inflammation therapy": "any RXQ_RX drug of the paper's list: metformin, ACEI (-pril), ARB (-sartan), "
                                             "SGLT2i (-gliflozin), DPP-4i (-gliptin), GLP-1RA (-glutide, exenatide), "
                                             "finerenone",
                "metformin use": "RXQ_RX name contains METFORMIN",
                "insulin use": "DIQ050 = 1 (taking insulin now)",
                "ASCVD": "CHD, angina, heart attack or stroke (MCQ160C/D/E/F)",
                "CHF": "MCQ160B = 1",
                "race": "RIDRETH1 5 groups (Table 1)",
                "education": "3 levels (lt HS, HS/GED, above HS); 'Others' (refused/unknown) missing then imputed",
                "smoking": "never / former / now (Table 1)",
                "BMI": "continuous (Table 1, Table 3 per unit)",
            },
            "notes": "b2 builder, written blind to the first builder"}

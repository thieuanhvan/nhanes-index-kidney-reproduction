"""M1 second builder (b2), 1c8c318fda (source withheld), NHANES part.
Spec: UHR per SD, CKD = eGFR (CKD-EPI 2021) < 60, Model 3, age >= 45, NHANES 1999-2010, weighted.
Sources in fulltext_txt/1c8c318fda.txt: population (line 18), UHR (23), CKD (26), covariates (29-30),
statistics (33-34), Table 1 (99-148), Table 3 (206-221).
"""
import numpy as np

REC_ID = "1c8c318fda"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010"]


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["uhr"] = lib.INDEX["UHR"][0](df)
    e = df.egfr_ckdepi2021
    df["y"] = (e < 60).astype(float).where(e.notna())
    # marital: married (DMDMARTL 1) vs others (2-6); 77/99 missing
    mar = lib.raw(df, s("DEMO"), "DMDMARTL")
    df["married"] = np.where(mar == 1, 1.0, np.where(mar.between(2, 6), 0.0, np.nan))
    # diabetes: FPG >= 126, HbA1c >= 6.5, self-reported diagnosis, insulin or diabetes pills
    pills = lib.raw(df, s("DIQ"), ["DIQ070", "DID070"])
    dpos = (df.glucose >= 126) | (df.hba1c >= 6.5) | (df.DIQ010 == 1) | (df.DIQ050 == 1) | (pills == 1)
    dobs = df.DIQ010.isin([1, 2, 3]) | df.glucose.notna() | df.hba1c.notna()
    df["dm"] = np.where(dpos, 1.0, np.where(dobs, 0.0, np.nan))
    # lipid-lowering prescription: BPQ100D 1 = now taking prescribed medicine for cholesterol;
    # not asked (not told to take medicine) = 0 when the BPQ section was answered; 7/9 missing
    b100 = lib.raw(df, s("BPQ"), "BPQ100D")
    df["lipid_rx"] = np.where(b100 == 1, 1.0, np.where((b100 == 2) | (b100.isna() & df.BPQ020.isin([1, 2])), 0.0, np.nan))
    # smoking: yes (current or former, SMQ020 1) vs never (SMQ020 2)
    df["smk"] = np.where(df.SMQ020 == 1, 1.0, np.where(df.SMQ020 == 2, 0.0, np.nan))
    # drinking: yes (current or former: >= 12 drinks in any one year or in lifetime) vs never (< 12 drinks in lifetime)
    a1 = lib.raw(df, s("ALQ"), ["ALQ100", "ALD100", "ALQ101"])
    a110 = lib.raw(df, s("ALQ"), "ALQ110")
    df["drk"] = np.where((a1 == 1) | (a110 == 1), 1.0, np.where((a1 == 2) & (a110 == 2), 0.0, np.nan))
    dom = (df.age >= 45) & df.uhr.notna() & df.scr.notna()
    df["x"] = lib.sd_scale(df, "uhr", dom)
    terms = ["x", "female", "age"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += ["married", "bmi", "tg_serum", "tc", "cvd_history", "dm", "hypertension_any_140", "crp_mgL", "lipid_rx",
              "smk", "drk"]
    df["w"] = lib.pooled_weight(df, "mec")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "cohort": "NHANES part (spec reading_1)",
                "Model 3 covariates": "Model 2 set plus the nine added variables (spec reading_1)",
                "CKD": "eGFR CKD-EPI 2021 < 60 (as printed)",
                "exposure": "UHR = SUA mg/dL / HDL mg/dL, z-scored by the unweighted SD on the domain",
                "age": ">= 45",
                "survey weighting": "pooled MEC weight (WTMEC4YR for 1999-2002, WTMEC2YR after; no fasting variable used)",
                "triglycerides": "serum biochemistry triglycerides LBXSTR (all MEC participants): the paper names no fasting "
                                 "subsample, uses no fasting weight, and Table 1 reports TG for all 10968",
                "race": "RIDRETH1 5 groups, reference non-Hispanic white",
                "education": "3 levels, reference less than high school",
                "marital": "married vs others (widowed, divorced, separated, never married, living with partner)",
                "smoking": "yes = at least 100 cigarettes in life (current or former), no = never",
                "drinking": "never = < 12 drinks in lifetime (ALQ100/ALD100/ALQ101 = 2 and ALQ110 = 2); yes otherwise",
                "hypertension": "mean SBP >= 140 or mean DBP >= 90, self-report, or antihypertensive medication "
                                "(hypertension_any_140)",
                "diabetes": "FPG >= 126, HbA1c >= 6.5, self-report DIQ010 = 1, insulin or diabetes pills",
                "CVD": "self-report of CHF, CHD, angina, MI or stroke (cvd_history); 'medication history' not operationalised "
                       "(no drug class named)",
                "lipid-lowering drugs": "BPQ100D = 1; not asked (BPQ section answered) = 0",
                "CRP": "crp_mgL linear",
                "continuous covariates": "linear (the paper standardises them; scaling does not change the UHR OR)"},
            "notes": "b2 independent builder 10/12/2026."}

"""M1 second builder (b2), 3865be04bf (source withheld). FIB4 and CKD.
Spec: FIB4 continuous per 1 unit (umol formula as written), CKD, Model 3 (9 covariates, Table 2 footnote), NHANES 2005-2016 plus
2017-March 2020 pre-pandemic file, sample weights. Sources in fulltext_txt/3865be04bf.txt: population line 12, CKD and FIB4 line 17,
mortality linkage line 20, eGFR equation lines 21-22, covariates line 25, weights and age handling line 28, Table 1 lines 141-195,
Table 2 footnote line 206.
"""
import os
import numpy as np
import pandas as pd

REC_ID = "3865be04bf"
CYCLES = ["2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2020"]
LMF = ["2005_2006", "2007_2008", "2009_2010", "2011_2012", "2013_2014", "2015_2016", "2017_2018"]


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def _mortality_elig(df, lib):
    """ELIGSTAT from the 2019 public-use linked mortality files (col 15; SEQN cols 1-6). 2019-2020 participants are not linked."""
    parts = []
    for y in LMF:
        p = os.path.join(lib.nc.ROOT, "linked-mortality-2019", f"NHANES_{y}_MORT_2019_PUBLIC.dat")
        if os.path.exists(p):
            parts.append(pd.read_fwf(p, colspecs=[(0, 6), (14, 15)], names=["SEQN", "eligstat"], dtype=str))
    m = pd.concat(parts, ignore_index=True)
    m["SEQN"] = pd.to_numeric(m.SEQN, errors="coerce")
    m["eligstat"] = pd.to_numeric(m.eligstat, errors="coerce")
    m = m.dropna(subset=["SEQN"]).drop_duplicates("SEQN").set_index("SEQN")["eligstat"]
    return pd.Series(m.reindex(df.SEQN.astype(float)).to_numpy(float), index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["x"] = lib.INDEX["FIB4_ukat"][0](df)
    df["y"] = df["ckd_2009"]   # eGFR < 60 (CKD-EPI 2009 creatinine with race, Equation 1) or UACR >= 30

    # survival outcome available: linked, eligible (ELIGSTAT == 1)
    df["eligstat"] = _mortality_elig(df, lib)
    # viral hepatitis, cirrhosis, active liver disease: MCQ170L == 1 (still has a liver condition); P file also MCQ510C (cirrhosis), MCQ510D (viral hepatitis)
    m = s("MCQ")
    l170 = lib.raw(df, m, "MCQ170L")
    c510 = lib.raw(df, m, "MCQ510C")
    d510 = lib.raw(df, m, "MCQ510D")
    liver = (l170 == 1) | (c510 == 3) | (d510 == 4)

    # covariates
    df["race"] = df["race1"]
    df["poor"] = (df.pir < 1).astype(float).where(df.pir.notna())
    df["smoke"] = _flag(df, df.SMQ020 == 1, df.SMQ020.isin([1, 2]))
    # drinking: current drinker = any drink in the past 12 months; never = otherwise
    a = s("ALQ")
    y12 = lib.raw(df, a, ["ALQ101", "ALD100"])
    life12 = lib.raw(df, a, "ALQ110")
    f120 = lib.raw(df, a, "ALQ120Q")
    f120 = f120.where(~f120.isin([777, 999]))
    cur_a = (f120 >= 1)
    obs_a = f120.notna() | ((y12 == 2) & (life12 == 2))
    a111 = lib.raw(df, a, "ALQ111")
    a121 = lib.raw(df, a, "ALQ121")
    a121 = a121.where(~a121.isin([77, 99]))
    cur_p = (a121 >= 1) & (a121 <= 10)
    obs_p = a121.notna() | (a111 == 2)
    is_p = df.cycle == "2017-2020"
    df["drink"] = _flag(df, cur_a, obs_a).where(~is_p, _flag(df, cur_p, obs_p))
    # physical activity high = any vigorous or moderate activity (2005-2006 PAD200/PAD320; later GPAQ work or recreation)
    p = s("PAQ")
    pad200, pad320 = lib.raw(df, p, "PAD200"), lib.raw(df, p, "PAD320")
    g = {k: lib.raw(df, p, k) for k in ["PAQ605", "PAQ620", "PAQ650", "PAQ665"]}
    hi_e = _flag(df, (pad200 == 1) | (pad320 == 1), pad200.isin([1, 2, 3]) | pad320.isin([1, 2, 3]))
    anyg = (g["PAQ605"] == 1) | (g["PAQ620"] == 1) | (g["PAQ650"] == 1) | (g["PAQ665"] == 1)
    obsg = g["PAQ605"].isin([1, 2]) | g["PAQ620"].isin([1, 2]) | g["PAQ650"].isin([1, 2]) | g["PAQ665"].isin([1, 2])
    hi_l = _flag(df, anyg, obsg)
    df["pa_high"] = hi_e.where(df.cycle == "2005-2006", hi_l)
    # education 3 levels; age 18-19 from DMDEDUC3 where released
    ed3 = lib.raw(df, s("DEMO"), "DMDEDUC3")
    ed_y = pd.Series(np.select([ed3.isin(list(range(0, 13)) + [55, 66]), ed3.isin([13, 14]), ed3 == 15],
                               ["lt_hs", "hs_ged", "gt_hs"], default=""), index=df.index).replace("", np.nan)
    df["educ"] = df.educ3.where(df.age >= 20, ed_y).astype(object)
    df["htn"] = df["hypertension_any_140"]
    # diabetes: self-report, insulin/pills, FPG >= 126, random glucose >= 200, OGTT >= 200
    ogtt = lib.raw(df, s("OGTT"), "LBXGLT")
    pos = ((df.DIQ010 == 1) | (df.DIQ050 == 1) | (df.DIQ070 == 1) | (df.glucose >= 126)
           | (df.glucose_serum >= 200) | (ogtt >= 200))
    obs = df.DIQ010.isin([1, 2, 3]) | df.glucose.notna() | df.glucose_serum.notna() | ogtt.notna()
    df["dm"] = _flag(df, pos, obs)

    terms = ["x", "female"]
    terms += lib.dummies(df, "race", "nh_white")
    terms += ["poor", "smoke", "drink", "pa_high"]
    terms += lib.dummies(df, "educ", "lt_hs")
    terms += ["htn", "dm"]

    df["w"] = lib.pooled_weight(df, "mec")
    dom = (df.age >= 18) & (df.eligstat == 1) & ~liver & df.x.notna() & df.y.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "marital status in Model 3": "not included, Table 2 footnote 9 covariates (reading_1)",
                "cycles": "2005-2006 to 2015-2016 plus 2017-March 2020 pre-pandemic file (reading_1)",
                "exposure": "FIB4 per 1 unit with the paper's umol/L formula (locked index FIB4_ukat)",
                "age": "not in the model (paper: FIB4 contains age)",
                "survival outcome": "ELIGSTAT == 1 in the 2019 public linked mortality files; 2019-2020 participants of the P file have no linkage and drop",
                "liver exclusion": "MCQ170L == 1, and in the P file MCQ510C (cirrhosis) or MCQ510D (viral hepatitis); hepatitis serology/HEQ files not downloaded, so lab-defined viral hepatitis cannot be applied",
                "PIR": "poor = PIR < 1 (below poverty line)",
                "smoking": "yes = >= 100 cigarettes lifetime (SMQ020), Table 1 yes/no with no missing level",
                "drinking": "current = any drink in past 12 months (ALQ120Q >= 1; P file ALQ121 >= 1), else never",
                "physical activity": "high = any vigorous or moderate work or recreational activity (2005-2006 PAD200/PAD320), else low",
                "education": "3 levels; age 18-19 from DMDEDUC3 (absent in the P file)",
                "hypertension": "SBP >= 140, DBP >= 90, self-report, medication (hypertension_any_140)",
                "diabetes": "DIQ010, DIQ050, DIQ070, FPG >= 126, random serum glucose >= 200, OGTT >= 200 (2005-2016); HbA1c not in the paper's list",
                "eGFR equation": "CKD-EPI 2009 with race (Equation 1 coefficients)",
                "weights": "MEC weights pooled (WTMEC2YR, WTMECPRP for the P file), smallest subsample used (labs, CBC)",
                "race": "RIDRETH1 5 groups"},
            "notes": ("second independent builder (b2), written before first execution. Observation, not acted on: the paper's FIB4 "
                      "quartile cuts (0.63, 0.92, 1.35) look like the usual U/L scale, while the locked formula uses umol/L "
                      "(values about 1/7.7 of the U/L scale)")}

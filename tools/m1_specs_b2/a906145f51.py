"""M1 second builder (b2), a906145f51 (source withheld). SHR and CKD in diabetes.
Spec: SHR quintile 1 vs quintile 3, CKD = eGFR <= 60 or UACR >= 30, Model 3, NHANES 1999-March 2020, MEC weights over 21.2 years.
Sources in fulltext_txt/a906145f51.txt: sections Study design and population, Outcomes and exposure definitions, Covariates definitions, Statistical analysis; Tables 1 to 3.
"""
import re
import numpy as np
import pandas as pd

REC_ID = "a906145f51"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010",
          "2011-2012", "2013-2014", "2015-2016", "2017-2020"]
ANTIDIAB = (r"insulin|metformin|glipizide|glyburide|glimepiride|gliclazide|tolbutamide|tolazamide|chlorpropamide|acetohexamide|"
            r"glitazone|gliptin|gliflozin|glutide|exenatide|lixisenatide|tirzepatide|pramlintide|repaglinide|nateglinide|acarbose|miglitol")
RASI = r"pril\b|sartan\b|aliskiren"
STATIN = r"(?:atorva|simva|prava|rosuva|lova|fluva|pitava|ceriva)statin"


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def _rx(lib, df, pattern):
    """1/0 any prescription drug matching pattern. Name column RXD240B in 1999-2002, RXDDRUG later (lib.rx_any reads RXDDRUG only)."""
    rx, stems = re.compile(pattern, re.I), lib.stems("RXQ_RX")
    out = pd.Series(np.nan, index=df.index, dtype=float)
    for c in df.cycle.unique():
        x = lib._read(c, stems[c])
        name = "RXDDRUG" if "RXDDRUG" in x.columns else "RXD240B"
        use = "RXDUSE" if "RXDUSE" in x.columns else "RXD030"
        nm = x[name].map(lambda v: v.decode("latin-1") if isinstance(v, bytes) else str(v))
        t = pd.DataFrame({"SEQN": x.SEQN, "h": nm.str.contains(rx), "ok": x[use].isin([1, 2])}).groupby("SEQN").any()
        v = t.h.astype(float).where(t.ok)
        m = (df.cycle == c).to_numpy()
        out[m] = v.reindex(df.loc[m, "SEQN"]).to_numpy(float)
    return out


def build(lib):
    df = lib.table(CYCLES)
    s = lib.stems
    df["shr"] = lib.INDEX["SHR"][0](df)
    df["y"] = ((df.uacr >= 30) | (df.egfr_ckdepi2009 <= 60)).astype(float).where(df.uacr.notna() & df.egfr_ckdepi2009.notna())

    dm = (df.hba1c >= 6.5) | (df.DIQ010 == 1) | (df.DIQ050 == 1)
    dialysis = lib.raw(df, s("KIQ_U"), "KIQ025") == 1
    liver = lib.raw(df, s("MCQ"), "MCQ160L") == 1
    cancer = lib.raw(df, s("MCQ"), "MCQ220") == 1
    dom = (df.age >= 20) & dm & ~dialysis & ~liver & ~cancer & df.shr.notna() & df.y.notna()

    # exposure: quintiles, reference quintile 3
    lib.quantile_dummies(df, "shr", dom, k=5)
    qs = []
    for j in (1, 2, 4, 5):
        df[f"shr_v3_q{j}"] = (df["shr_qgroup"] == j).astype(float).where(df["shr_qgroup"].notna())
        qs.append(f"shr_v3_q{j}")

    df["race4"] = df.race1.map({"mexican_american": "hispanic", "other_hispanic": "hispanic", "nh_white": "nh_white",
                                "nh_black": "nh_black", "other_multi": "other"}).astype(object)
    # alcohol g/day from the day-1 dietary recall
    st = {**s("DR1TOT"), "1999-2000": "DRXTOT", "2001-2002": "DRXTOT_B"}
    g = lib.raw(df, st, ["DR1TALCO", "DRXTALCO"])
    heavy = np.where(df.female == 1, 14.0, 28.0)
    df["alcohol"] = pd.Series(np.select([g.isna(), g <= 0, g >= heavy], ["", "none", "heavy"], default="moderate"),
                              index=df.index).replace("", np.nan).astype(object)
    # diabetes duration: age minus age at diagnosis; undiagnosed = own category as in Table 1
    d = s("DIQ")
    told = lib.raw(df, d, ["DID040", "DID040Q", "DIQ040Q"])
    told = told.where(told != 666, 0.0)
    told = told.where(~told.isin([777, 999, 77777, 99999]))
    unit = lib.raw(df, d, ["DID040G", "DIQ040G"])
    told = told.where(unit != 2, 0.0)
    dur = (df.age - told).clip(lower=0)
    undiag = df.DIQ010.isin([2, 3])
    df["dm_dur"] = pd.Series(np.select([undiag, dur < 6, dur < 10, dur < 20, dur >= 20],
                                       ["5_missed", "1_lt5", "2_6to9", "3_10to19", "4_ge20"], default=""),
                             index=df.index).replace("", np.nan).astype(object)
    df["anemia"] = _flag(df, ((df.female == 0) & (df.hgb < 13)) | ((df.female == 1) & (df.hgb < 12)), df.hgb.notna())
    df["rx_dm"], df["rx_rasi"], df["rx_statin"] = _rx(lib, df, ANTIDIAB), _rx(lib, df, RASI), _rx(lib, df, STATIN)

    terms = qs + ["age", "female", "bmi"]
    terms += lib.dummies(df, "race4", "nh_white")
    terms += lib.dummies(df, "smoking", "never")
    terms += lib.dummies(df, "alcohol", "none")
    terms += lib.dummies(df, "dm_dur", "1_lt5")
    terms += ["dx_hypertension", "cvd_history", "anemia", "uric_acid", "bun", "rx_dm", "rx_rasi", "rx_statin"]

    df["w"] = lib.pooled_weight(df, "mec")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "shr_v3_q1", "weight": "w",
            "readings": {
                "main category": "quintile 1 vs quintile 3, Model 3 (reading_1)",
                "continuous estimate": "category estimate kept (reading_1)",
                "weight type": "MEC weights 4/21.2 WTMEC4YR, 2/21.2 WTMEC2YR, 3.2/21.2 WTMECPRP (reading_1)",
                "quintiles": "unweighted quintiles on the analytic population; weighted cuts are not stated",
                "random blood glucose": "serum glucose of the biochemistry panel (locked index function), / 18 to mmol/L",
                "age": "age >= 20 (over 20 years read as the usual NHANES adult limit, as in the locked index configuration)",
                "diabetes": "HbA1c >= 6.5, DIQ010 = 1 or insulin DIQ050 = 1; oral drugs are not in the paper's definition",
                "dialysis": "KIQ025 = 1 excluded; the item is not in the available 1999-2000 files, nobody excluded there",
                "hepatic insufficiency": "ever told of a liver condition, MCQ160L = 1, excluded",
                "malignant tumor": "MCQ220 = 1 excluded",
                "missing exclusion items": "only a yes excludes",
                "eGFR": "CKD-EPI 2009 with race (equation not stated); <= 60 as written",
                "race": "4 groups as in Table 1 (Hispanic combined)",
                "alcohol": "grams per day from the day-1 dietary recall (only day available in all cycles): 0, below 28 men / 14 women, at or above",
                "DM duration": "age minus age at diagnosis; completed years 0-5, 6-9, 10-19, >= 20 (Table 1 leaves year 5 unassigned, put in the first group); told no or borderline = missed diagnosis",
                "hypertension": "self-report BPQ020 (medical history by questionnaire)",
                "CVD": "any of MCQ160B-F; 0 needs all five answered",
                "anemia": "hemoglobin < 13 g/dL men, < 12 g/dL women",
                "drugs": "prescription file RXQ_RX for antidiabetic drugs, RASi (ACE inhibitors, ARB, aliskiren) and statins; no prescription = 0",
                "continuous covariates": "age, BMI, uric acid, BUN"},
            "notes": "second independent builder (b2), written before first execution; no imputation stated by the paper"}

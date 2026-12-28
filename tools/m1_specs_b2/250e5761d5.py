"""M1 second builder (b2), 250e5761d5 (source withheld). AVAI and CKD.
Spec: AVAI per 1 unit, Model 3, NHANES 2007-2018, unweighted. Sources: fulltext_txt/250e5761d5.txt Survey description
(population, 'No record' categories), CKD definition, Covariates, Table 1 (coding), Table 2 footnote (Model 3 list).
AVAI formula from the JATS display formula (lib.INDEX['AVAI_mmol']).
"""
import numpy as np

REC_ID = "250e5761d5"
CYCLES = ["2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]


def _withna(vals, known, na="no_record"):
    out = np.asarray(vals, dtype=object).copy()
    out[~np.asarray(known, bool)] = na
    return out


def build(lib):
    df = lib.table(CYCLES)
    s = lambda b: lib.stems(b)
    df["x"] = lib.INDEX["AVAI_mmol"][0](df)
    egfr = df.egfr_ckdepi2009
    ok = df.uacr.notna() & egfr.notna()
    df["y"] = ((df.uacr > 30) | (egfr < 60)).astype(float).where(ok)
    dom = (df.age >= 20) & df.x.notna() & ok
    # covariates (Table 2 footnote): age, sex, race, BMI, education, smoke, drink, activity, diabetes, hypertension
    df["age50"] = (df.age >= 50).astype(float).where(df.age.notna())
    df["race4"] = df.race1.map({"mexican_american": "mexican", "nh_black": "nh_black", "nh_white": "nh_white",
                                "other_hispanic": "other", "other_multi": "other"})
    b = df.bmi
    df["bmi_cat"] = np.select([b < 25, b <= 30, b > 30], ["normal", "over", "obese"], default="").astype(object)
    df.loc[b.isna(), "bmi_cat"] = np.nan
    df["edu"] = _withna(df.educ3.fillna(""), df.educ3.notna())
    df["smoke"] = _withna(np.where(df.SMQ020 == 1, "yes", "no"), df.SMQ020.isin([1, 2]))
    a101 = lib.raw(df, s("ALQ"), "ALQ101")
    a111 = lib.raw(df, s("ALQ"), "ALQ111")
    a121 = lib.raw(df, s("ALQ"), "ALQ121")
    yes = (a101 == 1) | a121.between(1, 7)
    no = (a101 == 2) | (a111 == 2) | a121.isin([0, 8, 9, 10])
    df["drink"] = _withna(np.where(yes, "yes", "no"), yes | no)
    # physical activity: GPAQ MET-min/week = MET x days x minutes; vigorous 8, moderate 4, walk/bike 4; < 600 inactive
    met = 0.0
    for q, d, m, v in [("PAQ605", "PAQ610", "PAD615", 8), ("PAQ620", "PAQ625", "PAD630", 4), ("PAQ635", "PAQ640", "PAD645", 4),
                       ("PAQ650", "PAQ655", "PAD660", 8), ("PAQ665", "PAQ670", "PAD675", 4)]:
        days = lib.raw(df, s("PAQ"), d)
        mins = lib.raw(df, s("PAQ"), m)
        days = days.where(days <= 7)
        mins = mins.where(mins < 7777)
        part = (v * days * mins).where(lib.raw(df, s("PAQ"), q) == 1)
        met = met + part.fillna(0.0)
    df["inactive"] = (met < 600).astype(float)
    df["diab"] = _withna(np.where(df.DIQ010 == 1, "yes", "no"), df.DIQ010.isin([1, 2, 3]))
    df["htn"] = _withna(np.where(df.BPQ020 == 1, "yes", "no"), df.BPQ020.isin([1, 2]))
    terms = ["x", "age50", "female"]
    terms += lib.dummies(df, "race4", "nh_white")
    terms += lib.dummies(df, "bmi_cat", "normal")
    terms += lib.dummies(df, "edu", "lt_hs")
    terms += lib.dummies(df, "smoke", "no")
    terms += lib.dummies(df, "drink", "no")
    terms += ["inactive"]
    terms += lib.dummies(df, "diab", "no")
    terms += lib.dummies(df, "htn", "no")
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": None,
            "readings": {
                "covariates": "Table 2 footnote list, no PIR (reading_1)",
                "weighting": "unweighted (reading_1)",
                "ACR": "> 30 mg/g strictly (reading_1)",
                "eGFR": "CKD-EPI 2009 with race (version not stated)",
                "missing covariates": "kept as 'No record' categories in the regression, as the paper states (education, smoke, drink, diabetes, hypertension)",
                "age": "coded as in Table 1: < 50 vs >= 50 (Table 1 '>50'; age 50 put in the upper group)",
                "race": "4 groups as in Table 1: Mexican American, NH Black, NH White, Others (other Hispanic + other)",
                "BMI": "normal < 25, overweight 25-30, obese > 30 (30.0 in overweight, as written)",
                "education": "3 levels (DMDEDUC2 1-2, 3, 4-5) plus No record",
                "smoke": "smoked >= 100 cigarettes (SMQ020)",
                "drink": "ALQ101 >= 12 drinks in 1 year (2007-2016); 2017-2018 ALQ121 frequency >= once a month (>= 12 times past year), no = ALQ111 never or ALQ121 0/8-10",
                "activity": "GPAQ MET-min/week from work vigorous/moderate, walk/bike, recreational vigorous/moderate (8/4/4/8/4); missing or no activity = 0; inactive < 600 (Table 1 has no No record for activity)",
                "diabetes, hypertension": "self-reported physician diagnosis (DIQ010 == 1; BPQ020 == 1)",
            },
            "notes": "b2 builder"}

"""M1 second builder (b2), cde66dda6a (source withheld).
Spec: METS-VF per 1 unit, CKD (eGFR < 60 or UACR > 30), Model 3, age >= 20, NHANES 1999-2018, weighted.
Sources in fulltext_txt/cde66dda6a.txt: population (line 13), METS-VF (18-19), CKD and eGFR (24-25),
covariates (28-30), statistics (33-34), Table 1 (77-121), Table 2 (123-133).
"""
import numpy as np, pandas as pd

REC_ID = "cde66dda6a"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014",
          "2015-2016", "2017-2018"]
# ALQ121 (2017-2018) frequency category -> drinking days per year
ALQ121_DAYS = {0: 0, 1: 365, 2: 286, 3: 182, 4: 104, 5: 52, 6: 30, 7: 12, 8: 9, 9: 4.5, 10: 1.5}


def _drinks_past_year(lib, df):
    """Drinks in the past 12 months = drinking days per year x usual drinks per drinking day (ALQ130).
    Never drinkers (< 12 drinks lifetime, or 2017-2018 never had a drink) and no drinking day in the past year = 0."""
    s = lib.stems("ALQ")
    a1 = lib.raw(df, s, ["ALQ100", "ALD100", "ALQ101"]); a110 = lib.raw(df, s, "ALQ110"); a111 = lib.raw(df, s, "ALQ111")
    q = lib.raw(df, s, "ALQ120Q").where(lambda v: v <= 366); u = lib.raw(df, s, "ALQ120U")
    days_old = q * u.map({1: 52.0, 2: 12.0, 3: 1.0})
    days_old = days_old.where(q != 0, 0.0)
    days_new = lib.raw(df, s, "ALQ121").map(ALQ121_DAYS)
    new = df.cycle == "2017-2018"
    days = days_new.where(new, days_old)
    per_day = lib.raw(df, s, "ALQ130").where(lambda v: ~v.isin([77, 99, 777, 999]))
    never = ((a1 == 2) & (a110 == 2)).where(~new, a111 == 2)
    drinks = days * per_day
    drinks = drinks.where(~(days == 0), 0.0)
    drinks = drinks.where(~never, 0.0)
    return drinks


def _exercise(lib, df):
    """1 if >= 2 moderate-to-vigorous leisure exercise sessions per week, or (2011-2018, where asked) the participant
    reports now increasing exercise (MCQ370B / MCQ371B = 1). 2007-2018: days per week of vigorous (PAQ655) plus
    moderate (PAQ670) recreational activity, 0 when PAQ650/PAQ665 = 2. 1999-2006: times in past 30 days of
    moderate/vigorous leisure activities (PAQIAF PADTIMES) x 7/30; 0 when PAD200 and PAD320 are both no/unable."""
    s = lib.stems("PAQ")
    sess = pd.Series(np.nan, index=df.index)
    v = lib.raw(df, s, "PAQ650"); vd = lib.raw(df, s, "PAQ655").where(lambda t: t.between(1, 7))
    m = lib.raw(df, s, "PAQ665"); md = lib.raw(df, s, "PAQ670").where(lambda t: t.between(1, 7))
    vv = pd.Series(np.where(v == 2, 0.0, np.where(v == 1, vd, np.nan)), index=df.index)
    mm = pd.Series(np.where(m == 2, 0.0, np.where(m == 1, md, np.nan)), index=df.index)
    gp = vv + mm
    iaf = {"1999-2000": "PAQIAF", "2001-2002": "PAQIAF_B", "2003-2004": "PAQIAF_C", "2005-2006": "PAQIAF_D"}
    p200 = lib.raw(df, s, "PAD200"); p320 = lib.raw(df, s, "PAD320")
    for c in df.cycle.unique():
        msk = (df.cycle == c).to_numpy()
        if c in iaf:
            a = lib._read(c, iaf[c])
            if a is None:
                continue
            a = a[a.PADLEVEL.isin([1, 2])]
            t = a.PADTIMES.where(a.PADTIMES.between(1, 3000))
            g = a.assign(t=t).groupby("SEQN").t.sum(min_count=1) * 7 / 30
            val = g.reindex(df.loc[msk, "SEQN"]).to_numpy(float)
            none = (p200[msk].isin([2, 3]) & p320[msk].isin([2, 3])).to_numpy()
            ans = (p200[msk].isin([1, 2, 3]) & p320[msk].isin([1, 2, 3])).to_numpy()
            sess[msk] = np.where(none, 0.0, np.where(ans, val, np.nan))
        else:
            sess[msk] = gp[msk].to_numpy()
    plan = lib.raw(df, lib.stems("MCQ"), ["MCQ370B", "MCQ371B"])
    ex = np.where((sess >= 2) | (plan == 1), 1.0, np.where(sess.notna(), 0.0, np.nan))
    return pd.Series(ex, index=df.index)


def build(lib):
    df = lib.table(CYCLES)
    df["x"] = lib.INDEX["METS-VF_3.329"][0](df).replace([np.inf, -np.inf], np.nan)
    e = df.egfr_ckdepi2009
    df["y"] = ((df.uacr > 30) | (e < 60)).astype(float).where(df.uacr.notna() & e.notna())
    df["pir3"] = np.select([df.pir < 1.3, df.pir <= 3.5, df.pir > 3.5], ["lt1.3", "1.3-3.5", "gt3.5"], default="").astype(object)
    df.loc[df.pir.isna(), "pir3"] = np.nan
    d = _drinks_past_year(lib, df)
    df["alc12"] = (d >= 12).astype(float).where(d.notna())
    df["exercise"] = _exercise(lib, df)
    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "race1", "nh_white")
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += lib.dummies(df, "pir3", "lt1.3")
    terms += ["alc12", "dx_hypertension", "dx_diabetes", "exercise", "albumin_serum", "scr", "ldl", "hdl", "tg",
              "u_alb", "u_cr"]
    df["w"] = lib.pooled_weight(df, "fasting")
    dom = (df.age >= 20) & df.x.notna() & df.uacr.notna() & e.notna()
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "CKD": "eGFR < 60 or UACR > 30 mg/g, either criterion (spec reading_1); '>' as printed",
                "eGFR equation": "printed coefficients are CKD-EPI 2009 with race: egfr_ckdepi2009",
                "survey weighting": "spec reading_1 (weight not named): the NCHS pooled weight of the smallest subsample "
                                    "used, the fasting subsample (FPG, TG, LDL): lib.pooled_weight 'fasting' "
                                    "(WTSAF4YR 1999-2002, WTSAF2YR after, divided by the number of 2-year periods)",
                "METS-VF": "lib.INDEX['METS-VF_3.329'] (CFG key); METS-IR as ln(2*FPG + TG)*BMI/ln(HDL), the printed "
                           "'Ln((2+FPG)+TG)' read as the standard formula; gender 1 male",
                "age": ">= 20",
                "race": "RIDRETH1 5 groups, reference non-Hispanic white",
                "education": "3 levels (Table 1), reference below high school",
                "PIR": "3 categories < 1.3, 1.3-3.5, > 3.5 as in Table 1, reference < 1.3",
                "alcohol intake": "yes = at least 12 drinks in the past 12 months, computed as drinking days per year "
                                  "(ALQ120Q/ALQ120U; 2017-2018 ALQ121 category midpoints) x ALQ130 drinks per drinking day; "
                                  "never drinkers and no drinking day = 0 drinks",
                "hypertension, diabetes": "definition not given: self-reported diagnosis (BPQ020, DIQ010; borderline = no)",
                "exercise routine": ">= 2 moderate-to-vigorous leisure sessions in a week (2007-2018 PAQ655 + PAQ670 days; "
                                    "1999-2006 PAQIAF times in past 30 days x 7/30) or self-reported 'now increasing "
                                    "exercise' (MCQ370B/MCQ371B, asked 2011-2018 only)",
                "labs": "serum albumin, serum creatinine, LDL, HDL, TG (fasting LBXTR), urine albumin, urine creatinine linear"},
            "notes": "b2 independent builder 10/12/2026."}

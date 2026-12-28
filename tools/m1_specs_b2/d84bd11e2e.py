"""M1 second builder (b2), d84bd11e2e (source withheld). CMI and DKD.
Spec: Log2-CMI per 1 unit, DKD (eGFR < 60 and/or UACR >= 30) among adults with diabetes, Model 3 (Table 3 footnote, no BMI),
NHANES 1999-2018, weighted. Sources in fulltext_txt/d84bd11e2e.txt: exclusions line 13, indices line 16, diabetes and DKD line 19,
covariates line 22, models and log2 line 25-26, Table 2 line 67-110, Table 3 footnote line 141.
"""
import numpy as np
import pandas as pd

REC_ID = "d84bd11e2e"
CYCLES = ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008", "2009-2010",
          "2011-2012", "2013-2014", "2015-2016", "2017-2018"]
EARLY = ["1999-2000", "2001-2002", "2003-2004", "2005-2006"]
WK = 30 / 7   # weeks in the 30-day recall


def _flag(df, pos, obs):
    return pd.Series(np.where(pos, 1.0, np.where(obs, 0.0, np.nan)), index=df.index)


def _met_gpaq(df, lib):
    """MET-min/week 2007-2018 GPAQ: work vig 8, work mod 4, transport 4, rec vig 8, rec mod 4."""
    p = lib.stems("PAQ")
    tot = pd.Series(0.0, index=df.index)
    for flag, days, mins, met in [("PAQ605", "PAQ610", "PAD615", 8), ("PAQ620", "PAQ625", "PAD630", 4),
                                  ("PAQ635", "PAQ640", "PAD645", 4), ("PAQ650", "PAQ655", "PAD660", 8),
                                  ("PAQ665", "PAQ670", "PAD675", 4)]:
        f, d, m = lib.raw(df, p, flag), lib.raw(df, p, days), lib.raw(df, p, mins)
        d = d.where((d >= 1) & (d <= 7))
        m = m.where(m < 7777)
        tot = tot + pd.Series(np.where(f == 2, 0.0, np.where(f == 1, d * m * met, np.nan)), index=df.index)
    return tot


def _met_early(df, lib):
    """MET-min/week 1999-2006: leisure activities (PAQIAF, PADMETS x PADTIMES x PADDURAT over 30 days) + walking/bicycling
    for transport (PAD020, PAQ050Q/U, PAD080, MET 4.0) + home/yard tasks (PAQ100, PAD120, PAD160, MET 4.5)."""
    p = lib.stems("PAQ")
    out = pd.Series(np.nan, index=df.index)
    # leisure
    leis = pd.Series(np.nan, index=df.index)
    iaf = {"1999-2000": "PAQIAF", "2001-2002": "PAQIAF_B", "2003-2004": "PAQIAF_C", "2005-2006": "PAQIAF_D"}
    for c, st in iaf.items():
        x = lib._read(c, st)
        mk = (df.cycle == c).to_numpy()
        if x is None or not mk.any():
            continue
        t, du, me = x["PADTIMES"], x["PADDURAT"], x["PADMETS"]
        ok = (t < 7777) & (du < 7777) & me.notna()
        v = (me * t * du).where(ok)
        bad = x.loc[~ok, "SEQN"].unique()
        sm = v.groupby(x["SEQN"]).sum(min_count=1)
        sm[sm.index.isin(bad)] = np.nan
        leis[mk] = (sm.reindex(df.loc[mk, "SEQN"]).fillna(0.0) / WK).to_numpy()
        # persons with an unusable activity record stay missing
        leis[mk & df.SEQN.isin(bad).to_numpy()] = np.nan
    # transport
    d020, q050, u050, d080 = (lib.raw(df, p, k) for k in ["PAD020", "PAQ050Q", "PAQ050U", "PAD080"])
    q050 = q050.where(q050 < 7777)
    d080 = d080.where(d080 < 7777)
    per_wk = np.select([u050 == 1, u050 == 2, u050 == 3], [q050 * 7, q050, q050 / WK], default=np.nan)
    trans = pd.Series(np.where(d020 == 2, 0.0, np.where(d020 == 1, per_wk * d080 * 4.0, np.nan)), index=df.index)
    # home / yard tasks
    q100, d120, d160 = (lib.raw(df, p, k) for k in ["PAQ100", "PAD120", "PAD160"])
    d120 = d120.where(d120 < 7777)
    d160 = d160.where(d160 < 7777)
    home = pd.Series(np.where(q100 == 2, 0.0, np.where(q100 == 1, d120 * d160 * 4.5 / WK, np.nan)), index=df.index)
    has_paq = df.has_paq == 1
    out[has_paq] = (leis + trans + home)[has_paq]
    return out


def build(lib):
    df = lib.table(CYCLES)
    cmi = lib.INDEX["CMI"][0](df)
    df["x"] = np.log2(cmi.where(cmi > 0))
    df["y"] = df["ckd_2009"]

    # physical activity: active if MET-min/week >= 500
    met = _met_early(df, lib).where(df.cycle.isin(EARLY), _met_gpaq(df, lib))
    df["active"] = (met >= 500).astype(float).where(met.notna())
    # race 4 groups
    df["race"] = df.RIDRETH1.map({1: "mexican_american", 2: "other", 3: "nh_white", 4: "nh_black", 5: "other"})
    # PIR low <= 1.39, medium > 1.39 and <= 3.49, high > 3.49
    df["pir_c"] = pd.Series(np.select([df.pir <= 1.39, df.pir <= 3.49, df.pir > 3.49], ["low", "medium", "high"], default=""),
                            index=df.index).replace("", np.nan).astype(object)
    # hyperlipidemia: HDL <= 40 men / <= 50 women, TG >= 150, TC >= 200, LDL >= 130 (mg/dL), or cholesterol-lowering medication
    b100 = lib.raw(df, lib.stems("BPQ"), "BPQ100D")
    hdl_low = ((df.female == 0) & (df.hdl <= 40)) | ((df.female == 1) & (df.hdl <= 50))
    pos = hdl_low | (df.tg >= 150) | (df.tc >= 200) | (df.ldl >= 130) | (b100 == 1)
    obs = df.tg.notna() & df.tc.notna() & df.hdl.notna()
    df["hyperlip"] = _flag(df, pos, obs)

    terms = ["x", "age", "female"]
    terms += lib.dummies(df, "race", "nh_white")
    terms += lib.dummies(df, "pir_c", "low")
    terms += ["active"]
    terms += lib.dummies(df, "educ3", "lt_hs")
    terms += lib.dummies(df, "smoking", "never")
    terms += ["cvd_history", "hypertension_any_140", "hyperlip"]

    df["w"] = lib.pooled_weight(df, "fasting")
    dom = ((df.age >= 20) & (df.pregnant != 1) & (df.diabetes_any == 1) & df.x.notna() & df.bmi.notna()
           & df.height.notna() & df.waist.notna() & df.tg.notna() & df.hdl.notna() & df.y.notna())
    return {"df": df, "domain": dom, "y": "y", "terms": terms, "target": "x", "weight": "w",
            "readings": {
                "BMI in Model 3": "not included, Table 3 footnote (reading_1)",
                "population / outcome": "DKD among participants with diabetes by the paper's criteria (self-report, insulin or pills, FPG >= 126, HbA1c >= 6.5 = diabetes_any); type 1 not separable (reading_1)",
                "exposure": "log2(CMI), CMI = WHtR x TG/HDL (locked index CMI), OR per 1 log2 unit",
                "index completeness": "CMI, ABSI, BRI, VAI, LAP inputs required: waist, height, BMI, TG, HDL",
                "eGFR equation": "CKD-EPI 2009 with race (not stated); DKD needs eGFR and UACR",
                "pregnancy": "RIDEXPRG == 1 excluded",
                "PIR": "methods cut points <= 1.39, <= 3.49, > 3.49 (Table 2 labels 1.3/3.5 read as rounding)",
                "race": "4 groups: NH white, NH black, Mexican American, other (other Hispanic + other/multi)",
                "education": "3 levels from the methods (less than high school / high school graduate or GED / above high school), educ3",
                "smoking": "never / former / current",
                "physical activity": "active = MET-min/week >= 500; 2007-2018 GPAQ work, transport, recreation (MET 8 vigorous, 4 moderate/transport); 1999-2006 leisure PAQIAF (PADMETS x times x minutes / 30 days x 7) + transport walking/bicycling (MET 4.0) + home/yard tasks (MET 4.5)",
                "CVD": "CHF, CHD, angina, heart attack, stroke (cvd_history)",
                "hypertension": "self-report, medication, SBP >= 140 or DBP >= 90 (hypertension_any_140)",
                "hyperlipidemia": "HDL <= 40 men / <= 50 women, TG >= 150, TC >= 200, LDL >= 130, or BPQ100D == 1",
                "age": "continuous",
                "weights": "fasting subsample (TG and LDL from the morning fasting sample), pooled WTSAF4YR 1999-2002 and WTSAF2YR"},
            "notes": "second independent builder (b2), written before first execution"}

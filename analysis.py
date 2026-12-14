"""
Diet, energy intake and body size in levothyroxine-treated US adults
NHANES 2007-2012 - preliminary analysis

Author: Alae-Eddine Abbassi

Usage:
    1. Download the NHANES .xpt files listed in README.md into data/
    2. pip install -r requirements.txt
    3. python analysis.py      (tables in results/)
    4. python make_figure.py   (figure_diet.png)
"""
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
HERE = Path(__file__).parent
DATA, OUT = HERE / "data", HERE / "results"
OUT.mkdir(exist_ok=True)

TSH_LO, TSH_HI = 0.34, 5.6
# Plausible energy intake (Willett): women 500-3500 kcal/d, men 800-4200 kcal/d
KCAL = {2: (500, 3500), 1: (800, 4200)}

NUTRIENTS = {  # NHANES variable: (label, unit)
    "DR1TPROT": ("Protein", "g"),
    "DR1TCARB": ("Carbohydrate", "g"),
    "DR1TSUGR": ("Total sugars", "g"),
    "DR1TTFAT": ("Total fat", "g"),
    "DR1TSFAT": ("Saturated fat", "g"),
    "DR1TFIBE": ("Dietary fibre", "g"),
    "DR1TCALC": ("Calcium", "mg"),
    "DR1TIRON": ("Iron", "mg"),
    "DR1TMAGN": ("Magnesium", "mg"),
    "DR1TZINC": ("Zinc", "mg"),
    "DR1TSELE": ("Selenium", "µg"),
    "DR1TVD": ("Vitamin D", "µg"),
    "DR1TVB12": ("Vitamin B12", "µg"),
    "DR1TSODI": ("Sodium", "mg"),
    "DR1TCAFF": ("Caffeine", "mg"),
    "DR1TALCO": ("Alcohol", "g"),
}


def read(name):
    return pd.read_sas(DATA / f"{name}.xpt", format="xport", encoding="latin1")


# ---------------------------------------------------------------- data
rows = []
for c in "EFG":
    dm = read(f"DEMO_{c}")[["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR",
                            "SDMVPSU", "SDMVSTRA", "RIDEXPRG"]]
    dr = read(f"DR1TOT_{c}")
    dr = dr[["SEQN", "WTDRD1", "DR1DRSTZ", "DR1DAY", "DR1TKCAL"] + list(NUTRIENTS)]
    bm = read(f"BMX_{c}")[["SEQN", "BMXWT", "BMXBMI", "BMXWAIST"]]
    rx = read(f"RXQ_RX_{c}")
    drug = rx["RXDDRUG"].fillna("").str.upper()
    lt4 = set(rx.SEQN[drug.str.contains("LEVOTHYROXINE")])
    other = set(rx.SEQN[drug.str.contains("LIOTHYRONINE|THYROID|LIOTRIX")])
    mcq = read(f"MCQ_{c}")[["SEQN", "MCQ160M"]]
    th = read(f"THYROD_{c}")[["SEQN", "LBXTSH1"]]
    x = dm.merge(dr, on="SEQN").merge(bm, on="SEQN", how="left") \
          .merge(mcq, on="SEQN", how="left").merge(th, on="SEQN", how="left")
    x["cycle"] = c
    x["LT4"] = x.SEQN.isin(lt4).astype(int)
    x["other_TH"] = x.SEQN.isin(other)   # any T3-containing or unspecified thyroid preparation, with or without LT4
    rows.append(x)

X = pd.concat(rows, ignore_index=True)
n0 = len(X)
flow = [("Participants with a day-1 dietary recall record", n0)]
X = X[X.RIDAGEYR >= 20]; flow.append(("Aged 20 or older", len(X)))
X = X[(X.DR1DRSTZ == 1) & (X.WTDRD1 > 0)]; flow.append(("Reliable recall, positive dietary weight", len(X)))
X = X[X.RIDEXPRG != 1]; flow.append(("Not pregnant", len(X)))
X = X[~X.other_TH]; flow.append(("No liothyronine or desiccated thyroid", len(X)))
lo = X.RIAGENDR.map(lambda s: KCAL[s][0]); hi = X.RIAGENDR.map(lambda s: KCAL[s][1])
X = X[X.DR1TKCAL.between(lo, hi)].copy(); flow.append(("Plausible energy intake", len(X)))
flow.append(("  of whom levothyroxine users", int(X.LT4.sum())))
pd.DataFrame(flow, columns=["step", "n"]).to_csv(OUT / "flow.csv", index=False)

X["W3"] = X.WTDRD1 / 3
X["w"] = X.W3 / X.W3.mean()
X["female"] = (X.RIAGENDR == 2).astype(int)
X["psu"] = X.SDMVSTRA.astype(int) * 10 + X.SDMVPSU.astype(int)
X["pir"] = X.INDFMPIR.fillna(X.INDFMPIR.median())
X["weekend"] = X.DR1DAY.isin([1, 6, 7]).astype(int)          # Friday-Sunday recall
X["kcal_per_kg"] = X.DR1TKCAL / X.BMXWT
X["obese"] = (X.BMXBMI >= 30).astype(float).where(X.BMXBMI.notna())
for v in NUTRIENTS:
    X[v + "_d"] = 1000 * X[v] / X.DR1TKCAL                    # density per 1000 kcal

COV = "RIDAGEYR + I(RIDAGEYR**2) + female + C(RIDRETH1) + pir + C(cycle) + weekend"


def wmean(s, w):
    m = s.notna()
    return np.average(s[m], weights=w[m])


def ratio_of_means(df, y, cov):
    """% difference in mean, LT4 vs controls: log-link GLM (quasi-Poisson), robust SEs."""
    df = df.dropna(subset=[y])
    m = smf.glm(f"{y} ~ LT4 + {cov}", df, family=sm.families.Poisson(), var_weights=df.w) \
           .fit(cov_type="cluster", cov_kwds={"groups": df.psu})
    b, (lo, hi) = m.params["LT4"], m.conf_int().loc["LT4"]
    return 100 * (np.exp(b) - 1), 100 * (np.exp(lo) - 1), 100 * (np.exp(hi) - 1), m.pvalues["LT4"], len(df)


def odds_ratio(df, y, cov):
    df = df.dropna(subset=[y])
    m = smf.glm(f"{y} ~ LT4 + {cov}", df, family=sm.families.Binomial(), var_weights=df.w) \
           .fit(cov_type="cluster", cov_kwds={"groups": df.psu})
    return (np.exp(m.params["LT4"]), *np.exp(m.conf_int().loc["LT4"]), m.pvalues["LT4"], len(df))


def bh(p):
    p = np.asarray(p); k = len(p); o = np.argsort(p)
    q = p[o] * k / np.arange(1, k + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(k); out[o] = np.minimum(q, 1)
    return out


# ---------------------------------------------------------------- table 1: characteristics
def describe(d):
    return {"n": len(d), "age, mean": wmean(d.RIDAGEYR, d.W3), "female, %": 100 * wmean(d.female, d.W3),
            "BMI, mean": wmean(d.BMXBMI, d.W3), "obesity, %": 100 * wmean(d.obese, d.W3),
            "energy, kcal/day": wmean(d.DR1TKCAL, d.W3), "energy, kcal/kg/day": wmean(d.kcal_per_kg, d.W3),
            "self-reported thyroid problem, %": 100 * wmean((d.MCQ160M == 1).astype(float), d.W3)}


pd.DataFrame({"Levothyroxine": describe(X[X.LT4 == 1]), "No thyroid hormone": describe(X[X.LT4 == 0])}) \
  .round(1).to_csv(OUT / "table1_characteristics.csv")

# ---------------------------------------------------------------- analyses
SAMPLES = {
    "A. main": X,
    "B. controls without self-reported thyroid problem": X[(X.LT4 == 1) | (X.MCQ160M != 1)],
    "C. women only": X[X.female == 1],
    "D. thyroid subsample, TSH 0.34-5.6": X[X.LBXTSH1.between(TSH_LO, TSH_HI)],
}
OUTC = [("DR1TKCAL", "Energy intake (kcal/day)", "body"),
        ("kcal_per_kg", "Energy intake per kg body weight", "body"),
        ("BMXBMI", "Body mass index", "body"),
        ("BMXWAIST", "Waist circumference", "body")] + \
       [(v + "_d", f"{lab} ({u}/1000 kcal)", "nutrient") for v, (lab, u) in NUTRIENTS.items()]

res = []
for sname, S in SAMPLES.items():
    cov = COV.replace(" + female", "") if sname.startswith("C.") else COV
    for y, lab, grp in OUTC:
        d = S.dropna(subset=[y])
        e, lo, hi, p, n = ratio_of_means(d, y, cov)
        lt, ct = d[d.LT4 == 1], d[d.LT4 == 0]
        res.append([sname, grp, lab, int((d.LT4 == 1).sum()), int((d.LT4 == 0).sum()),
                    wmean(lt[y], lt.W3), wmean(ct[y], ct.W3), e, lo, hi, p])
    # model with BMI adjustment for nutrient densities (main sample only)
R = pd.DataFrame(res, columns=["sample", "domain", "outcome", "n LT4", "n controls",
                               "LT4 weighted mean", "controls weighted mean",
                               "% difference (adjusted)", "CI95 low", "CI95 high", "p"])
R["q (FDR within sample)"] = R.groupby("sample").p.transform(lambda s: pd.Series(bh(s.values), index=s.index))
R.round(4).to_csv(OUT / "table2_diet_body.csv", index=False)

# obesity odds ratio
ob = [[s, *odds_ratio(S, "obese", COV.replace(" + female", "") if s.startswith("C.") else COV)]
      for s, S in SAMPLES.items()]
pd.DataFrame(ob, columns=["sample", "OR obesity", "CI95 low", "CI95 high", "p", "n"]).round(4) \
  .to_csv(OUT / "table3_obesity.csv", index=False)

pd.set_option("display.width", 250)
print(pd.read_csv(OUT / "flow.csv").to_string(index=False))
print(pd.read_csv(OUT / "table1_characteristics.csv").to_string(index=False))
print(R[R["sample"] == "A. main"].round(3).to_string(index=False))
print(R[R["sample"] != "A. main"][["sample", "outcome", "% difference (adjusted)", "CI95 low", "CI95 high", "q (FDR within sample)"]].round(3).to_string(index=False))
print(pd.read_csv(OUT / "table3_obesity.csv").to_string(index=False))

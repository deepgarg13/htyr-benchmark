#!/usr/bin/env python3
"""Reproduce attempt 5 exactly and add bootstrap intervals.

Mirrors 25_holdout.py (same descriptors, same RF, random_state=42) so the
reported rho must come back identical. Adds a 5,000-resample CI on the
size-corrected rho and on EF@20%.
"""
import os
import numpy as np, pandas as pd
from scipy.stats import spearmanr, linregress
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from sklearn.ensemble import RandomForestRegressor
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.expanduser("~/hTYR_Platform")
CUR = f"{ROOT}/data/curated"
DESC = ["MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors",
        "NumRotatableBonds", "NumAromaticRings", "FractionCSP3",
        "HeavyAtomCount", "RingCount", "NHOHCount", "NOCount"]
fn = {n: f for n, f in Descriptors.descList if n in DESC}

def featurise(df):
    df = df[df.smiles.notna()].copy()
    ms = [Chem.MolFromSmiles(s) for s in df.smiles]
    ok = [i for i, m in enumerate(ms) if m is not None]
    df = df.iloc[ok].reset_index(drop=True); ms = [ms[i] for i in ok]
    return df, np.array([[fn[n](m) for n in DESC] for m in ms])

dev, Xd = featurise(pd.read_csv(f"{CUR}/dev.csv"))
mask = dev.pAct_median.notna().values
model = RandomForestRegressor(n_estimators=500, min_samples_leaf=2,
                              random_state=42, n_jobs=-1)
model.fit(Xd[mask], dev[mask].pAct_median.values)

hold, Xh = featurise(pd.read_csv(f"{CUR}/holdout.csv"))
pred = model.predict(Xh)
y = hold.pAct_median.values
heavy = Xh[:, DESC.index("HeavyAtomCount")]
n = len(y)

def corrected(p, yy, hv):
    sl = linregress(hv, p)
    return spearmanr(p - (sl.slope * hv + sl.intercept), yy).statistic

def ef20(p, yy):
    k = max(1, int(round(0.20 * len(yy))))
    base = (yy >= 5.5).mean()
    return (yy[np.argsort(-p)[:k]] >= 5.5).mean() / base if base else np.nan

raw = spearmanr(pred, y).statistic
rho = corrected(pred, y, heavy)
ef = ef20(pred, y)

rng = np.random.default_rng(20261217)
b_rho, b_ef = [], []
for _ in range(5000):
    i = rng.integers(0, n, n)
    if len(np.unique(y[i])) < 5 or np.ptp(heavy[i]) == 0:
        continue
    b_rho.append(corrected(pred[i], y[i], heavy[i]))
    b_ef.append(ef20(pred[i], y[i]))
lo, hi = np.percentile(b_rho, [2.5, 97.5])
elo, ehi = np.percentile([v for v in b_ef if np.isfinite(v)], [2.5, 97.5])

print(f"ATTEMPT 5 — sealed holdout, n = {n}")
print(f"  raw rho              {raw:+.3f}")
print(f"  size-corrected rho   {rho:+.3f}   95% CI [{lo:+.3f}, {hi:+.3f}]")
print(f"     recorded in ATTEMPTS.md: +0.467  ->  {'MATCH' if abs(rho-0.467)<0.001 else 'MISMATCH, investigate'}")
print(f"     condition 1' >= 0.30 : {'PASS' if rho >= 0.30 else 'FAIL'}"
      f"   (lower bound {'above' if lo >= 0.30 else 'below'} threshold)")
print(f"  EF@20%               {ef:.2f}    95% CI [{elo:.2f}, {ehi:.2f}]")
print(f"     condition 2 >= 2.0  : {'PASS' if ef >= 2.0 else 'FAIL'}")
print(f"  bootstrap resamples used: {len(b_rho)}/5000")

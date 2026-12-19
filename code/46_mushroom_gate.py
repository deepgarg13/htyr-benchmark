#!/usr/bin/env python3
"""Evaluate the mushroom positive control, side by side with the human runs.

Both sides are computed by the SAME function from their committed score files, so the
comparison cannot be an artefact of different analysis code. Adds bootstrap confidence
intervals on every size-corrected rho.

Usage: python code/46_mushroom_gate.py [A_natural|B_matched|both]
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr, linregress
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.expanduser("~/hTYR_Platform")
CUR, RES = f"{ROOT}/data/curated", f"{ROOT}/results"
sys.path.insert(0, f"{ROOT}/code")
from gate_v2 import run_gate_v2

ACTIVE, BOOT, PERM, RNG = 5.5, 5000, 10000, np.random.default_rng(20261127)

def heavy(smiles):
    out = []
    for s in smiles:
        m = Chem.MolFromSmiles(s) if isinstance(s, str) else None
        out.append(np.nan if m is None else m.GetNumHeavyAtoms())
    return np.asarray(out, float)

def corrected(score, pact, hv):
    sl = linregress(hv, score)
    return spearmanr(score - (sl.slope * hv + sl.intercept), pact)

def evaluate(bench, scores, label):
    """score: lower is better (docking affinity). Returns one row of the comparison."""
    d = bench.merge(scores, on="molecule_chembl_id", how="inner")
    if "role" in d:
        d = d[d.role != "decoy_mushroom_potent"]
    d = d[d.pAct_median.notna() & d.score.notna()].copy()
    d["_hv"] = heavy(d.smiles)
    d = d[np.isfinite(d._hv)]
    s = -d.score.to_numpy(float)          # higher = better predicted potency
    y = d.pAct_median.to_numpy(float)
    hv = d._hv.to_numpy(float)
    n = len(d)

    raw, p_raw = spearmanr(s, y)
    rho, p_rho = corrected(s, y, hv)

    boot = []
    for _ in range(BOOT):
        i = RNG.integers(0, n, n)
        if len(np.unique(y[i])) < 5:
            continue
        boot.append(corrected(s[i], y[i], hv[i]).statistic)
    lo, hi = np.percentile(boot, [2.5, 97.5]) if boot else (np.nan, np.nan)

    sl = linregress(hv, s)
    resid = s - (sl.slope * hv + sl.intercept)
    perm = np.array([spearmanr(resid, RNG.permutation(y)).statistic for _ in range(PERM)])
    p_perm = float((np.abs(perm) >= abs(rho)).mean())

    k = max(1, round(0.20 * n))
    base = (y >= ACTIVE).mean()
    ef = (y[np.argsort(-s)[:k]] >= ACTIVE).mean() / base if base else np.nan

    # the size null: rank by heavy-atom count alone
    null_rho = spearmanr(hv, y).statistic
    null_ef = (y[np.argsort(-hv)[:k]] >= ACTIVE).mean() / base if base else np.nan

    return dict(run=label, n=n, actives=int((y >= ACTIVE).sum()),
                raw=raw, rho=rho, lo=lo, hi=hi, p_perm=p_perm, ef=ef,
                c1=bool(rho >= 0.30), c2=bool(ef >= 2.0),
                null_rho=null_rho, null_ef=null_ef)

RUNS = [("A_vina", "vina"), ("B_ad4_q0", "ad4 q=0"), ("C_ad4_q2", "ad4 q=+2")]
which = sys.argv[1] if len(sys.argv) > 1 else "both"
sets = ["A_natural", "B_matched"] if which == "both" else [which]

rows = []

human = pd.read_csv(f"{CUR}/benchmark_v2.csv")
for rname, pretty in RUNS:
    f = f"{RES}/scores_{rname}.csv"
    if os.path.exists(f):
        rows.append(evaluate(human, pd.read_csv(f), f"HUMAN model / {pretty}"))

for sname in sets:
    bench = pd.read_csv(f"{CUR}/mushroom_{sname}.csv")
    for rname, pretty in RUNS:
        f = f"{RES}/mushroom_{sname}_{rname}.csv"
        if not os.path.exists(f):
            print(f"(missing {f} — skipped)"); continue
        rows.append(evaluate(bench, pd.read_csv(f), f"2Y9X crystal {sname[0]} / {pretty}"))
        print(f"\n{'='*70}\ngate_v2, unmodified — mushroom {sname} / {pretty}\n{'='*70}")
        run_gate_v2(bench, pd.read_csv(f), score_col="score",
                    higher_is_better=False, decoy_expected=False)

t = pd.DataFrame(rows)
print(f"\n{'='*94}\nCONTROL COMPARISON — conditions 1' and 2 only, as declared\n{'='*94}")
print(f"{'run':30s} {'n':>3} {'raw':>7} {'size-corr (95% CI)':>24} {'p':>7} {'EF':>6}  1'  2")
for _, r in t.iterrows():
    ci = f"{r.rho:+.3f} [{r.lo:+.3f},{r.hi:+.3f}]"
    print(f"{r.run:30s} {r.n:3d} {r.raw:+7.3f} {ci:>24} {r.p_perm:7.4f} {r.ef:6.2f}"
          f"  {'P' if r.c1 else 'F'}   {'P' if r.c2 else 'F'}")

print(f"\n{'size null (heavy atoms alone)':30s} {'':3} {'':7}")
for _, r in t.drop_duplicates('run').iterrows():
    print(f"  {r.run:28s} rho {r.null_rho:+.3f}   EF {r.null_ef:.2f}")

t.to_csv(f"{RES}/mushroom_control_summary.csv", index=False)
print(f"\nwrote {RES}/mushroom_control_summary.csv")

MIN_N = 50
partial = t[t.n < MIN_N]
for _, r in partial.iterrows():
    print(f"\n!! EXCLUDED from the verdict: {r.run} has n={r.n} — incomplete run, not interpretable")
mush = t[t.run.str.startswith("2Y9X") & (t.n >= MIN_N)]
if len(mush):
    print(f"\n(verdict over {len(mush)} complete mushroom run(s), n >= {MIN_N})")
    best = mush.loc[mush.rho.idxmax()]
    print(f"\nVERDICT: best mushroom run {best.run} — size-corrected rho {best.rho:+.3f} "
          f"[{best.lo:+.3f},{best.hi:+.3f}], EF {best.ef:.2f}")
    print("  conditions 1' and 2: " + ("PASS" if (best.c1 and best.c2) else "FAIL"))
    if not (best.c1 and best.c2):
        print("  -> docking fails on an experimental crystal structure with native-species data.")
        print("     The human receptor model is not the explanation for the human failure.")
    else:
        print("  -> the pipeline works under favourable conditions. The human failure is")
        print("     attributable to the receptor model or the human data, not to the method.")

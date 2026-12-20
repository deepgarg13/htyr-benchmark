#!/usr/bin/env python
"""48_learning_curves.py - learning curves for the human and mushroom benchmarks.

Two featurisations (12 RDKit descriptors; Morgan r=2, 2048 bits) x two split
types (random; Bemis-Murcko scaffold-disjoint) x a grid of training-set sizes.
Five independent replicates per point. Within a replicate the test set is drawn
BEFORE the training set and is therefore identical at every training-set size,
so points on one curve are measured against the same compounds.

Metric: size-corrected Spearman rho - predictions are regressed on heavy-atom
count and the residual is correlated with activity, so molecular size alone
cannot carry the ranking (see BENCHMARK_LOCKED.md, condition 1').

Writes results/learning_curves_rebuilt.csv
"""
import pathlib, sys, warnings
import numpy as np, pandas as pd
from scipy.stats import spearmanr, linregress
from sklearn.ensemble import RandomForestRegressor
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog("rdApp.*"); warnings.filterwarnings("ignore")

ROOT = pathlib.Path(__file__).resolve().parent.parent

def find(*names):
    for n in names:
        for p in (ROOT / "data/curated" / n, ROOT / "data" / n, ROOT / n):
            if p.exists():
                return p
    sys.exit(f"could not find any of {names} under {ROOT}")

bench = pd.read_csv(find("benchmark_v2.csv"))
multi = pd.read_csv(find("multitask_train.csv"))

DESC = ["MolWt","MolLogP","TPSA","NumHDonors","NumHAcceptors","NumRotatableBonds",
        "NumAromaticRings","FractionCSP3","HeavyAtomCount","RingCount","NHOHCount","NOCount"]
fn = {n: f for n, f in Descriptors.descList if n in DESC}
mgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
ACTIVE = 5.5

def prep(smiles, y):
    keep, mols = [], []
    for i, s in enumerate(smiles):
        m = Chem.MolFromSmiles(s) if isinstance(s, str) else None
        if m is not None and np.isfinite(y[i]):
            keep.append(i); mols.append(m)
    y = np.asarray(y, float)[keep]
    return dict(y=y,
                desc=np.array([[fn[n](m) for n in DESC] for m in mols], float),
                morgan=np.array([np.asarray(mgen.GetFingerprintAsNumPy(m), float) for m in mols]),
                heavy=np.array([m.GetNumHeavyAtoms() for m in mols], float),
                scaffold=np.array([MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False)
                                   or "__acyclic__" for m in mols]))

def corrected_rho(pred, y, heavy):
    sl = linregress(heavy, pred)
    return spearmanr(pred - (sl.slope * heavy + sl.intercept), y).statistic

def ef20(pred, y):
    k = max(1, int(round(0.20 * len(y))))
    base = (y >= ACTIVE).mean()
    return (y[np.argsort(-pred)[:k]] >= ACTIVE).mean() / base if base > 0 else np.nan

ycol = "pAct_median" if "pAct_median" in bench.columns else "pAct"
DATA = {
    "human":    prep(bench.smiles.values, bench[ycol].values),
    "mushroom": prep(multi[multi.task == "mushroom"].smiles.values,
                     multi[multi.task == "mushroom"].pAct.values),
}
GRID = {"human": [15, 25, 35, 45, 60], "mushroom": [50, 100, 200, 400, 700, 1000, 1300]}
REPEATS, TEST_FRAC = 5, 0.20

rows = []
for dname, d in DATA.items():
    n_all = len(d["y"])
    for feat in ("desc", "morgan"):
        X = d[feat]
        for split in ("random", "scaffold"):
            for n_train in GRID[dname]:
                rhos, efs, ntest = [], [], []
                for rep in range(REPEATS):
                    rng = np.random.default_rng(7000 + rep)
                    if split == "random":
                        perm = rng.permutation(n_all)
                        n_te = int(round(TEST_FRAC * n_all))
                        te, pool = perm[:n_te], perm[n_te:]
                    else:
                        uniq = rng.permutation(np.unique(d["scaffold"]))
                        n_sc_te = max(1, int(round(TEST_FRAC * len(uniq))))
                        te_sc = set(uniq[:n_sc_te])
                        te = np.array([i for i, s in enumerate(d["scaffold"]) if s in te_sc])
                        pool = np.array([i for i, s in enumerate(d["scaffold"]) if s not in te_sc])
                    if n_train > len(pool) or len(te) < 8:
                        continue
                    tr = rng.choice(pool, n_train, replace=False)
                    m = RandomForestRegressor(n_estimators=200, min_samples_leaf=2,
                                              random_state=rep, n_jobs=-1)
                    m.fit(X[tr], d["y"][tr])
                    p = m.predict(X[te])
                    rhos.append(corrected_rho(p, d["y"][te], d["heavy"][te]))
                    efs.append(ef20(p, d["y"][te])); ntest.append(len(te))
                if rhos:
                    rows.append(dict(dataset=dname, features=feat, split=split, n_train=n_train,
                                     n_test=int(np.mean(ntest)), reps=len(rhos),
                                     rho_mean=np.mean(rhos), rho_sd=np.std(rhos),
                                     ef_mean=np.mean(efs), ef_sd=np.std(efs)))
            print(f"  done {dname:9s} {feat:6s} {split}", flush=True)

cur = pd.DataFrame(rows)
out = ROOT / "results" / "learning_curves_rebuilt.csv"
cur.to_csv(out, index=False)

for dname in DATA:
    print(f"\n{'='*86}\n{dname.upper()}  (held-out test, 5 draws per point, RF 200 trees)\n{'='*86}")
    print(f"{'n_train':>8} | {'desc random':>14} {'desc scaffold':>14} | {'morgan random':>14} {'morgan scaffold':>15}")
    for n in GRID[dname]:
        cells = []
        for feat in ("desc", "morgan"):
            for split in ("random", "scaffold"):
                r = cur[(cur.dataset==dname)&(cur.features==feat)&(cur.split==split)&(cur.n_train==n)]
                cells.append(f"{r.rho_mean.iloc[0]:+.3f}+-{r.rho_sd.iloc[0]:.3f}" if len(r) else "-")
        print(f"{n:>8} | {cells[0]:>14} {cells[1]:>14} | {cells[2]:>14} {cells[3]:>15}")

print("\nEF@20% at the largest n, scaffold split:")
for dname in DATA:
    for feat in ("desc", "morgan"):
        r = cur[(cur.dataset==dname)&(cur.features==feat)&(cur.split=="scaffold")].sort_values("n_train").iloc[-1]
        print(f"  {dname:9s} {feat:6s} n={int(r.n_train):<5} EF {r.ef_mean:.2f}+-{r.ef_sd:.2f}  "
              f"{'PASS' if r.ef_mean>=2.0 else 'FAIL'} condition 2")
print(f"\nwrote {out}")

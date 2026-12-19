#!/usr/bin/env python3
"""Build the mushroom positive-control benchmarks and DECLARE them before docking.

Two sets, both n=76 to match the human evaluation set:
  A_natural  — stratified across the full mushroom pAct range (the favourable case)
  B_matched  — restricted to the human benchmark's range, 2.19–7.05 (like-for-like)

Set A asks: can this pipeline rank tyrosinase inhibitors under the best available
conditions — a real crystal structure, native species, abundant data, wide dynamic range?
Set B asks the same with the human set's dynamic range, so that any difference from the
human result is attributable to the receptor rather than to the spread of the labels.
"""
import os, hashlib, datetime
import numpy as np, pandas as pd

ROOT = os.path.expanduser("~/hTYR_Platform")
CUR = f"{ROOT}/data/curated"
N = 76
SEED = 20261127
HUMAN_LO, HUMAN_HI = 2.187087, 7.05

d = pd.read_csv(f"{CUR}/multitask_train.csv")
m = d[d.task == "mushroom"].dropna(subset=["smiles", "pAct"]).copy()
m = m.drop_duplicates(subset="ikey").reset_index(drop=True)
print(f"mushroom compounds with structures: {len(m)}")
print(f"  pAct {m.pAct.min():.2f} – {m.pAct.max():.2f}")

def stratify(df, n, seed):
    """Proportional draw across 10 potency quantile bins."""
    df = df.copy()
    df["_bin"] = pd.qcut(df.pAct, 10, labels=False, duplicates="drop")
    rng = np.random.default_rng(seed)
    take, nb = [], df._bin.nunique()
    for b, g in df.groupby("_bin"):
        k = max(1, round(n * len(g) / len(df)))
        take.append(g.iloc[rng.choice(len(g), min(k, len(g)), replace=False)])
    out = pd.concat(take).drop(columns="_bin")
    if len(out) > n:
        out = out.iloc[rng.choice(len(out), n, replace=False)]
    return out.sort_values("pAct").reset_index(drop=True)

sets = {
    "A_natural": stratify(m, N, SEED),
    "B_matched": stratify(m[(m.pAct >= HUMAN_LO) & (m.pAct <= HUMAN_HI)], N, SEED + 1),
}

lines = [f"# MUSHROOM POSITIVE CONTROL — DECLARED {datetime.date.today():%d-%m-%Y}", "",
         "Declared BEFORE any docking. Receptor: models/2Y9X_rec.pdbqt (experimental crystal,",
         "PDB 2Y9X, A. bisporus tyrosinase). Box centred on the 0TR crystal pose, dimensions",
         "copied from models/box.json so the search volume matches the human runs exactly.",
         "Scoring: identical to the human attempt 1 (vina, ad4 q=0, ad4 q=+2 on the metals).",
         "",
         "## Gate conditions that apply",
         "1'. size-corrected Spearman >= 0.30   — APPLIES",
         "2.  EF@20% >= 2.0, actives pAct >= 5.5 — APPLIES",
         "3.  anchor ordering                    — NOT APPLICABLE: condition 3 requires rucinol",
         "    to outrank kojic acid, which is the wrong expectation against mushroom tyrosinase.",
         "4.  decoy outside top 25%              — NOT APPLICABLE: the decoy is defined as",
         "    mushroom-potent and human-inactive, so it is a true active here.",
         "",
         "The frozen gate is NOT modified. gate_v2 is run unchanged and its full output recorded;",
         "the control's verdict is read from conditions 1' and 2 only, as declared here.",
         "",
         "## Sets", ""]

for name, s in sets.items():
    path = f"{CUR}/mushroom_{name}.csv"
    out = pd.DataFrame({
        "molecule_chembl_id": s.cid,
        "pAct_median": s.pAct,
        "smiles": s.smiles,
        "ikey": s.ikey,
    })
    out.to_csv(path, index=False)
    sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
    act = (out.pAct_median >= 5.5).sum()
    lines += [f"### {name}", f"File:   data/curated/mushroom_{name}.csv",
              f"SHA256: {sha}",
              f"N:      {len(out)}, pAct {out.pAct_median.min():.2f}–{out.pAct_median.max():.2f}"
              f" ({out.pAct_median.max()-out.pAct_median.min():.2f} log span)",
              f"Actives (pAct >= 5.5): {act}", f"Seed:   {SEED if name.startswith('A') else SEED+1}", ""]
    print(f"{name}: n={len(out)}  pAct {out.pAct_median.min():.2f}-{out.pAct_median.max():.2f}"
          f"  actives {act}  sha {sha[:12]}")

lines += ["## Interpretation, fixed in advance", "",
          "PASS (1' and 2) -> the pipeline works on a crystal structure with abundant native data.",
          "  The human failure is then attributable to the receptor model or the human data,",
          "  and improving the receptor becomes worthwhile.",
          "FAIL -> docking cannot rank tyrosinase inhibitors even against an experimental structure",
          "  with 1,622 compounds available. The human receptor is exonerated and the negative",
          "  result stands on much stronger ground.",
          "FAIL but materially better than human -> quantifies the cost of the model receptor.", ""]

open(f"{ROOT}/MUSHROOM_CONTROL_DECLARED.md", "w").write("\n".join(lines))
print(f"\ndeclared -> {ROOT}/MUSHROOM_CONTROL_DECLARED.md")

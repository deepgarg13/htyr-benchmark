#!/usr/bin/env python3
"""SMILES -> 3D -> pdbqt for the mushroom control sets. Mirrors 11_prep_ligands.py
(ETKDGv3 + MMFF + obabel) so the control is comparable to the human runs.
Writes to a separate directory; the human ligand set is untouched."""
import os, subprocess
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.expanduser("~/hTYR_Platform")
CUR, LIG = f"{ROOT}/data/curated", f"{ROOT}/ligands_mushroom"
os.makedirs(LIG, exist_ok=True)

df = pd.concat([pd.read_csv(f"{CUR}/mushroom_{s}.csv") for s in ("A_natural", "B_matched")])
df = df.drop_duplicates(subset="molecule_chembl_id")
df = df[df.smiles.notna()]
print(f"{len(df)} unique ligands to prepare")

ok, bad = 0, []
for i, (_, r) in enumerate(df.iterrows(), 1):
    tag = r.molecule_chembl_id.replace(":", "_")
    out = f"{LIG}/{tag}.pdbqt"
    if os.path.exists(out) and os.path.getsize(out) > 0:
        ok += 1
        continue
    m = Chem.MolFromSmiles(r.smiles)
    if m is None:
        bad.append((tag, "unparseable SMILES"))
        continue
    m = Chem.AddHs(m)
    if AllChem.EmbedMolecule(m, AllChem.ETKDGv3()) != 0:
        bad.append((tag, "embedding failed"))
        continue
    AllChem.MMFFOptimizeMolecule(m, maxIters=500)
    sdf = f"{LIG}/{tag}.sdf"
    Chem.SDWriter(sdf).write(m)
    p = subprocess.run(["obabel", sdf, "-O", out], capture_output=True)
    if os.path.exists(out) and os.path.getsize(out) > 0:
        ok += 1
    else:
        bad.append((tag, f"pdbqt conversion failed (rc={p.returncode})"))
    if i % 25 == 0:
        print(f"  {i}/{len(df)}", flush=True)

print(f"\nprepared: {ok}/{len(df)}")
for t, why in bad:
    print(f"  FAILED {t}: {why}")
if ok < 0.9 * len(df):
    raise SystemExit("too many prep failures - stop and investigate before docking")

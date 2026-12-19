#!/usr/bin/env python3
"""Dock the mushroom control sets into the 2Y9X crystal structure.

Same scoring conditions, same search-volume dimensions and same smina settings as the
human attempt 1, so that any difference is attributable to the receptor and the data.
Usage: python code/45_mushroom_dock.py [A_natural|B_matched|both] [exhaustiveness]
"""
import os, re, json, sys, subprocess
import numpy as np, pandas as pd

ROOT = os.path.expanduser("~/hTYR_Platform")
MOD, LIG, RES = f"{ROOT}/models", f"{ROOT}/ligands_mushroom", f"{ROOT}/results"
CUR = f"{ROOT}/data/curated"
os.makedirs(RES, exist_ok=True)

which = sys.argv[1] if len(sys.argv) > 1 else "both"
EXH = int(sys.argv[2]) if len(sys.argv) > 2 else 8
SETS = ["A_natural", "B_matched"] if which == "both" else [which]

# --- box: 0TR crystal pose, dimensions copied from the human run ---
xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                for l in open(f"{MOD}/0TR.pdb")
                if l.startswith(("ATOM", "HETATM"))])
if len(xyz) == 0:
    raise SystemExit("no atoms read from 0TR.pdb")
c = xyz.mean(0)
hb = json.load(open(f"{MOD}/box.json"))
box = {"center_x": float(c[0]), "center_y": float(c[1]), "center_z": float(c[2]),
       "size_x": hb["size_x"], "size_y": hb["size_y"], "size_z": hb["size_z"]}
json.dump(box, open(f"{MOD}/box_2y9x.json", "w"), indent=1)
print(f"0TR centroid {c.round(2)}  (19_redock.log reported [-10.02 -28.82 -43.60])")
print(f"box sizes {box['size_x']}/{box['size_y']}/{box['size_z']} — copied from the human run\n")

# --- receptor variant with formal Cu charge, built exactly as 12_dock.py does ---
src, chg = f"{MOD}/2Y9X_rec.pdbqt", f"{MOD}/2Y9X_rec_cu2.pdbqt"
if not os.path.exists(src):
    raise SystemExit(f"missing {src} — run 19_redock_fixed.py first, it writes this")
if not os.path.exists(chg):
    with open(chg, "w") as f:
        for l in open(src):
            if l.startswith(("ATOM", "HETATM")) and l.rstrip().endswith("Cu"):
                l = l[:70] + f"{2.000:7.3f}" + l[77:]
            f.write(l)
    print(f"wrote {chg} (Cu q=+2.00)")

RUNS = [("A_vina", src, "vina"), ("B_ad4_q0", src, "ad4_scoring"), ("C_ad4_q2", chg, "ad4_scoring")]

for sname in SETS:
    bench = pd.read_csv(f"{CUR}/mushroom_{sname}.csv")
    for rname, rec, scoring in RUNS:
        out_csv = f"{RES}/mushroom_{sname}_{rname}.csv"
        done = set(pd.read_csv(out_csv).molecule_chembl_id) if os.path.exists(out_csv) else set()
        rows, failed = [], 0
        todo = [m for m in bench.molecule_chembl_id if m not in done]
        print(f"== {sname} / {rname} ({scoring}) — {len(todo)} to run, {len(done)} done ==", flush=True)
        for i, mid in enumerate(todo, 1):
            lp = f"{LIG}/{mid.replace(':', '_')}.pdbqt"
            if not os.path.exists(lp):
                print(f"  {mid}: no ligand file"); failed += 1; continue
            cmd = ["smina", "-r", rec, "-l", lp, "--scoring", scoring,
                   "--center_x", str(box["center_x"]), "--center_y", str(box["center_y"]),
                   "--center_z", str(box["center_z"]), "--size_x", str(box["size_x"]),
                   "--size_y", str(box["size_y"]), "--size_z", str(box["size_z"]),
                   "--exhaustiveness", str(EXH), "--num_modes", "5",
                   "--seed", "42", "--cpu", "4"]
            p = subprocess.run(cmd, capture_output=True, text=True)
            if p.returncode != 0:
                print(f"  {mid}: smina rc={p.returncode} {p.stderr[:160]}"); failed += 1; continue
            m = re.search(r"^\s*1\s+(-?\d+\.\d+)", p.stdout, re.M)
            if m:
                rows.append({"molecule_chembl_id": mid, "score": float(m.group(1))})
            else:
                print(f"  {mid}: no score parsed"); failed += 1
            if i % 10 == 0:
                print(f"  {i}/{len(todo)}", flush=True)
                if rows:   # checkpoint so an interrupt loses nothing
                    df = pd.DataFrame(rows)
                    if os.path.exists(out_csv):
                        df = pd.concat([pd.read_csv(out_csv), df], ignore_index=True)
                    df.drop_duplicates("molecule_chembl_id").to_csv(out_csv, index=False)
                    rows = []
        if rows:
            df = pd.DataFrame(rows)
            if os.path.exists(out_csv):
                df = pd.concat([pd.read_csv(out_csv), df], ignore_index=True)
            df.drop_duplicates("molecule_chembl_id").to_csv(out_csv, index=False)
        n = len(pd.read_csv(out_csv)) if os.path.exists(out_csv) else 0
        print(f"  -> {out_csv}: {n} scored, {failed} failed\n", flush=True)
        if failed > 0.2 * len(bench):
            raise SystemExit(f"{failed} failures in {sname}/{rname} — stop, do not interpret")

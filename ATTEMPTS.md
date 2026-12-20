# Gate attempts

Every attempt against the frozen gate, pass or fail, logged before its result was known to be
good. Conditions are defined in `BENCHMARK_LOCKED.md`.

Condition 1' (size-corrected Spearman) is the gating criterion per the 24-11-2026 amendment.
Raw Spearman is reported but does not gate. Attempts 1a–1c were originally recorded against
raw rho only, because `code/gate.py` did not implement 1'; they are re-evaluated here under
`code/gate_v2.py`. See `CORRECTIONS.md` entry 1.

Evaluation set: `data/curated/benchmark_v2.csv` (77 scored + 1 unscored decoy).
Attempts 2–4 were evaluated on dev (51 incl. decoy). Attempt 5 opened the sealed holdout (27).

| # | date | approach | set | n | **1' size-corr rho** | raw rho | 2. EF@20% | 3. anchors | 4. decoy | verdict |
|---|------|----------|-----|---|---------------------|---------|-----------|-----------|----------|---------|
| 1a | 23-11-2026 | smina Vina, neutral ligands, 24 A box, deoxy Cu–Cu 4.36 A | full | 76/78 | **−0.001** (p=1.0) | +0.161 (p=0.16) | 1.32 FAIL | FAIL | n/a | **FAIL** |
| 1b | 23-11-2026 | smina AD4, q=0 | full | 76/78 | **−0.243** (p=0.034) | +0.086 (p=0.46) | 1.10 FAIL | FAIL | n/a | **FAIL** |
| 1c | 23-11-2026 | smina AD4, q=+2 on Cu | full | 76/78 | **−0.218** (p=0.059) | +0.101 (p=0.39) | 1.10 FAIL | FAIL | n/a | **FAIL** |
| 2 | 23-11-2026 | best-scoring pose per ligand | dev | 50 | **+0.182** (p=0.21) | −0.237 (p=0.097) | 0.88 FAIL | FAIL | 14/51 PASS | **FAIL** |
| 2-Cu | 23-11-2026 | best Cu-proximal pose | dev | 30/50 (60%) | +0.238 (p=0.20) † | −0.137 (p=0.47) | 0.88 FAIL | FAIL | 19/51 PASS | **FAIL** |
| 2b | 23-11-2026 | coordinating-pose filter: ligand O within 2.8 A of a Cu | dev | 18/50 (36%) | +0.095 (p=0.71) † | −0.200 (p=0.43) | 0.59 FAIL | FAIL | 1/51 FAIL | **FAIL** |
| 3 | — | no committed score file; not reconstructable | — | — | — | — | — | — | — | — |
| 4 | 24-11-2026 | calibrated metal term (`models/htyr_frozen.score`) + pocket-restricted box | dev | 50 | **+0.266** (p=0.061) | −0.264 (p=0.063) | 0.59 FAIL | FAIL | 18/51 PASS | **FAIL** |
| 5 | 24-11-2026 | RF, 12 RDKit descriptors, dev-trained, SINGLE sealed-holdout evaluation | holdout | 27 | **+0.467** [+0.090, +0.741] (perm. p=0.016) | +0.365 | 0.90 [0.00, 3.60] | — | — | **NOT ADJUDICABLE** ‡ |

‡ Both intervals straddle their thresholds: rho's lower bound 0.090 is below 0.30, EF's upper bound
3.60 is above 2.0. At n=27 the sealed holdout resolves neither condition. Re-running the frozen
script reproduces +0.467 exactly. See RESULTS.md section 4.

## Positive control — 2Y9X crystal, declared before docking

Set B_matched, n=76, potency range matched to the human benchmark. Conditions 1' and 2 only,
as declared in MUSHROOM_CONTROL_DECLARED.md; conditions 3 and 4 are human-specific. Human rows
recomputed from the same committed score files by the same function.

| Receptor | Scoring | raw rho | size-corrected rho (95% CI) | p | EF@20% |
|---|---|---|---|---|---|
| human model | vina | +0.161 | -0.001 [-0.241, +0.205] | 0.995 | 1.32 |
| human model | ad4 q=0 | +0.086 | -0.243 [-0.450, -0.037] | 0.036 | 1.10 |
| human model | ad4 q=+2 | +0.101 | -0.218 [-0.430, +0.018] | 0.056 | 1.10 |
| **2Y9X crystal** | vina | +0.115 | **+0.215** [-0.045, +0.435] | 0.063 | **1.01** |
| **2Y9X crystal** | ad4 q=0 | -0.008 | -0.052 [-0.288, +0.188] | 0.655 | **0.61** |
| **2Y9X crystal** | ad4 q=+2 | -0.004 | -0.023 [-0.272, +0.199] | 0.843 | **0.61** |

Size null by benchmark: human rho +0.236 / EF 1.32; mushroom B_matched rho +0.029 / EF 0.81.

All three crystal configurations FAIL. The human failure is therefore not attributable to the
receptor being a model. The two receptors are not distinguishable at n=76: every pair of
intervals overlaps.

† Low coverage. rho is computed over a self-selected subset of ligands that produced a qualifying
pose, and is not comparable to a full-set rho. Flagged automatically by `gate_v2.py`.

Attempt 5 is the only attempt to satisfy condition 1'. It failed condition 2, so the gate did not
open and no generative design was attempted.

Anchor-order detail for attempt 1a — `{rucinol: 58, kojic: 58, arbutin: 33, hydroquinone: 75}`.
Arbutin, which is nearly inactive against the human enzyme, is ranked 25 places better than
rucinol. The species mismatch reproduces inside the gate.

## Learning curves - 20-12-2026

Five replicates per point, RF 200 trees, size-corrected rho. Within a replicate the test
set is drawn before the training set and held fixed across every training size. Full
curves in results/learning_curves_rebuilt.csv; script code/48_learning_curves.py.

| Dataset | Features | Split | n_train | rho | EF@20% | Verdict |
|---|---|---|---|---|---|---|
| mushroom (1,622) | morgan | scaffold | 1,300 | **+0.633 +- 0.021** | **2.65 +- 0.29** | **PASS 1' and 2** |
| mushroom | morgan | scaffold | 1,000 | +0.651 +- 0.040 | - | - |
| mushroom | morgan | random | 1,000 | +0.805 +- 0.014 | - | - |
| mushroom | desc | scaffold | 1,300 | +0.281 +- 0.129 | 1.72 +- 0.25 | FAIL 2 |
| mushroom | desc | random | 1,000 | +0.621 +- 0.015 | - | - |
| human (77) | desc | scaffold | 60 | +0.512 +- 0.325 | 1.96 +- 1.28 | NOT ADJUDICABLE |
| human | morgan | scaffold | 60 | +0.253 +- 0.288 | 1.56 +- 1.01 | NOT ADJUDICABLE |

The human rows are not adjudicable for the same reason as attempt 5: the standard
deviations exceed the range of the curve. No training-set size can be estimated from
the human data, and the earlier 235-compound figure is withdrawn (CORRECTIONS.md 9).

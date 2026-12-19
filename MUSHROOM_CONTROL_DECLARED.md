# MUSHROOM POSITIVE CONTROL — DECLARED 27-11-2026

Declared BEFORE any docking. Receptor: models/2Y9X_rec.pdbqt (experimental crystal,
PDB 2Y9X, A. bisporus tyrosinase). Box centred on the 0TR crystal pose, dimensions
copied from models/box.json so the search volume matches the human runs exactly.
Scoring: identical to the human attempt 1 (vina, ad4 q=0, ad4 q=+2 on the metals).

## Gate conditions that apply
1'. size-corrected Spearman >= 0.30   — APPLIES
2.  EF@20% >= 2.0, actives pAct >= 5.5 — APPLIES
3.  anchor ordering                    — NOT APPLICABLE: condition 3 requires rucinol
    to outrank kojic acid, which is the wrong expectation against mushroom tyrosinase.
4.  decoy outside top 25%              — NOT APPLICABLE: the decoy is defined as
    mushroom-potent and human-inactive, so it is a true active here.

The frozen gate is NOT modified. gate_v2 is run unchanged and its full output recorded;
the control's verdict is read from conditions 1' and 2 only, as declared here.

## Sets

### A_natural
File:   data/curated/mushroom_A_natural.csv
SHA256: 59491469d4413bec3a24b95a43669281119aadcbae9d05e90b296c392d880257
N:      76, pAct 2.24–7.85 (5.61 log span)
Actives (pAct >= 5.5): 31
Seed:   20261127

### B_matched
File:   data/curated/mushroom_B_matched.csv
SHA256: c507a7ea3a7f28371b96b01a166587e8eaba921f99bf1cc757684292545fcb36
N:      76, pAct 2.59–7.05 (4.46 log span)
Actives (pAct >= 5.5): 25
Seed:   20261128

## Interpretation, fixed in advance

PASS (1' and 2) -> the pipeline works on a crystal structure with abundant native data.
  The human failure is then attributable to the receptor model or the human data,
  and improving the receptor becomes worthwhile.
FAIL -> docking cannot rank tyrosinase inhibitors even against an experimental structure
  with 1,622 compounds available. The human receptor is exonerated and the negative
  result stands on much stronger ground.
FAIL but materially better than human -> quantifies the cost of the model receptor.

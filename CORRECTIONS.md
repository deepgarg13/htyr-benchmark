# Corrections

Errors made during this work, with cause and fix. Published because a benchmark's value depends on
knowing how its numbers were arrived at, including the wrong ones. Two of these produced confident
wrong conclusions that would have redirected the project.

## 1. A calibration objective reported as receptor validation

Until 27-11-2026 this project described the human receptor as validated by a 1.78 A redock of the
co-crystal ligand 0TR. That figure fails as a validation claim in two independent ways.

It is **circular**: 1.78 A is the objective function of the metal-term calibration in
`23_rmsd_select.py`. Scoring parameters were scanned and the set minimising crystal-pose RMSD was
selected (2.09 A baseline, 1.78 A best) -- the log reads `Selected on crystal RMSD alone`.
Reporting the minimised value of one's own selection criterion as evidence of model quality is the
error the pre-registered gate exists to prevent, committed outside the gate's scope.

It is also **in the wrong structure**: that RMSD was measured in the fungal donor crystal 2Y9X, not
in the human model. `19_redock_fixed.py` docks into both receptors; only the 2Y9X block produces an
RMSD. The human block docks hydroquinone, for which no crystallographic pose exists, and reports
scores only.

*Consequence:* **the human receptor has no pose-level validation**, and none is obtainable -- no
crystallographic complex of human tyrosinase with any ligand exists.

*Related tension, now stated in the manuscript:* the metal term used in the best docking
configuration was calibrated in the fungal crystal and applied to the human model, in work arguing
that fungal data do not transfer to human.

*Fix:* the claim is withdrawn from the manuscript, RESULTS.md, the README and the lock file. The
2.09 A baseline and the 1.78 A calibrated value are reported as what they are. The positive control
that would resolve the underlying question -- the identical pipeline against 2Y9X with mushroom
potency data -- is recorded as the most important outstanding experiment.

*Found by tracing the figure back to its log instead of carrying it forward from notes.*

## 2. The frozen gate did not implement the frozen specification

`BENCHMARK_LOCKED.md`, amendment 24-11-2026, replaces condition 1 with condition 1': size-corrected
Spearman >= 0.30. The stated reason is that a null model ranking by heavy-atom count alone scores
rho 0.431 and therefore passes the original condition.

`code/gate.py` continued to compute raw Spearman and test `rho >= 0.30`. The strengthened condition
was written into the specification and never into the code. Attempts 1a–1c were recorded against a
criterion the project had already retired.

A second defect in the same file: condition 4 was skipped silently whenever the decoy was absent
from the scored set, leaving `decoy_ok = True`. An untested condition contributed a pass to the
verdict. A third: rows with missing pAct — the unscored decoy — propagated NaN into the Spearman
calculation, so attempts 2, 2b and 4 recorded `rho = nan` and were failed on the other conditions
alone.

*Fix:* `code/gate_v2.py` implements 1' as specified, drops non-finite rows before correlating,
flags low-coverage subsets explicitly, and distinguishes "condition untested" from "condition
passed". `code/gate.py` is **retained unmodified** for audit. All attempts are re-evaluated under
both gates in `ATTEMPTS.md`.

*Consequence, and it strengthens the conclusion:* under 1', Vina's rho falls from +0.161 to −0.001
and AD4's from +0.086 to −0.243. The apparent docking signal was molecular size throughout.

*Found before publication, by comparing the lock file against the code line by line rather than
trusting that they agreed.*

## 3. Silent subprocess failure reported as a scientific finding (twice)

**`20_metal_visibility.py`** — every docking cell returned an error. The script did not check
return codes, so an empty result matrix was interpreted and reported as "the metal centre is
invisible to the scoring function."

**`23_rmsd_select.py`** — the base scoring terms were built by string-splitting an existing scoring
file, which left a dangling weight and caused every generated scoring file to be rejected. With no
return-code check, the script re-read a stale output file from a previous run, producing 13
identical 2.09 A rows. That near-constant result almost triggered the project's stopping rule.

*Fix:* literal scoring terms instead of string manipulation; `os.remove(out)` before each run;
`raise SystemExit` on any non-zero return code.

*Note on the metal-visibility conclusion:* it was right, but for no reason available at the time.
`19_redock_fixed.py` later returned valid scores -- hydroquinone at -5.3 kcal/mol in the human
receptor with copper, with copper as zinc, and with no metal; 0TR at -6.20 in 2Y9X with and
without copper, at an identical pose. A correct conclusion drawn from a failed computation is
still a failed computation, and the manuscript reports this finding on the strength of the later
runs only.

*Rule adopted:* no script may interpret output it did not confirm was written by a successful
process. Entry 1 above is the same failure in a different costume — a condition that was never
evaluated being counted as satisfied.

## 4. Murine assays classified as human

B16 and other murine cell lines matched the HUMAN regex, producing a false HUMAN_ENZYME
classification in the provenance triage.

*Fix:* separate MURINE class; human regex narrowed and tested against known-murine strings.

## 5. Receptor residue numbering silently broken

pdbfixer renumbered the trimmed receptor from 1 in `10_prep_receptor.py`, and this was not
verified. 15 of 17 key active-site residues were consequently wrong, making the residue-level
interaction features in `38_interaction_fp.py` meaningless.

Caught only because a numbering assertion had been added later.

*Fix:* UniProt numbering recovered by aligning the receptor CA sequence against the P14679 FASTA
(offset +18, 458/458 identities), in `39_fix_numbering.py`. Numbering is now asserted, not assumed.

## 6. Invalid variance comparison

One mushroom subsample was scored 20 times and its cross-validation-seed standard deviation was
presented as comparable to between-subsample variance. These measure different things.

*Fix:* 150 independent subsample draws (`37_percentile.py`). The percentile and the
papers-per-compound figures in `RESULTS.md` section 7 come from that corrected analysis. The
"consistency multiplier" this entry previously pointed to does not: see entry 13.

## 7. Erroneous censoring note in the lock file

The lock file stated that hydroquinone and arbutin potencies were censored bounds flattened to
exact values. They are exact measured values: Roulier et al., *J Med Chem* 2020, Table 1 reports
hsTYR IC50 of 4,400 uM and 6,500 uM, matching the recorded pAct to within rounding.

*Fix:* struck by dated CORRECTION in `BENCHMARK_LOCKED.md`. The original claim is left visible
rather than deleted.

## 8. Over-strict literature classifier

The paper classifier treated any mention of mushroom tyrosinase as disqualifying, which hid the
most valuable sources: papers assaying both enzymes on the same compound series.

*Fix:* dual-assay papers promoted to highest priority. These supply the paired measurements used in
the transfer analysis.

## 9 - 20-12-2026 - A ceiling attributed to the literature was a limit of our featurisation

WHAT WAS CLAIMED. That scaffold-split performance on the aggregated literature tops out
near rho = 0.347, clearing condition 1' by a margin of 0.047; and that roughly 235
consistently measured compounds would be needed to reach rho = 0.40.

WHAT IS TRUE. Both figures were measured with the 12 RDKit descriptors of section 2.7.
Re-running the same curves with Morgan fingerprints (radius 2, 2048 bits) on the same
1,622 mushroom compounds gives scaffold-split rho = 0.651 at n = 1,000 and EF@20% =
2.65 +- 0.29 at n = 1,300 - clearing BOTH gate conditions, at a fiftieth of the
training-set size the old reading implied. The descriptor curve at the same n reaches
rho = 0.281 and EF 1.72 +- 0.25, and fails. The ceiling was ours, not the literature's.

THE 235-COMPOUND FIGURE IS WITHDRAWN, NOT REVISED. It came from interpolating a
human-data curve. Across training sizes 15 to 60 the four human configurations have
standard deviations of 0.25 to 0.39 over five draws, on test sets of 11 (scaffold) and
15 (random) compounds. The descriptors/scaffold series reads +0.089 at n = 25 and
+0.512 at n = 60 - a difference well inside its own error bars. Interpolating it
returns a number that is a property of the noise.

HOW IT WAS FOUND. A model-class comparison run for an unrelated reason showed mushroom
morgan/RF passing the gate under scaffold splitting, which the "literature ceiling"
reading said was impossible.

CONSEQUENCE. Manuscript title, abstract, section 3.7, Table 5, Figure 3, section 5.3
and the conclusions were rewritten. Section 3.5 gained a second positive control: the
gate is passable by a method of the class we applied, on data of the kind available,
so the human failures are not an artefact of thresholds set too high.

## 10 - 20-12-2026 - A chemical-series split was described throughout as a Bemis-Murcko scaffold split

WHAT WAS CLAIMED. That the learning curves in RESULTS.md section 5, the 0.464 -> 0.191 holdout
collapse, and the corresponding manuscript sections used a Bemis-Murcko scaffold split, grouped
with GroupKFold.

WHAT IS TRUE. Both 41_scaffold_split.py and 42_scaffold_curve.py group compounds by Butina
clustering of Morgan-1024 fingerprints at a Tanimoto distance cutoff of 0.5, and hold whole
clusters out across five folds assigned by permuting the cluster indices. Neither uses
Bemis-Murcko frameworks for splitting - 41 computes Murcko scaffolds only to print a count - and
neither uses GroupKFold. The scripts themselves call the groups "series"; the write-up called
them scaffolds.

SCALE OF THE DIFFERENCE. On the same 1,622 native-species compounds: 385 Butina series against
450 Murcko scaffolds. Two compounds can share a Murcko framework and fall in different series,
or the reverse. The two groupings are not interchangeable and results from them are not
comparable as like-for-like.

CONSEQUENCE FOR CORRECTION 9. Entry 9 attributed the rho 0.347 ceiling to the 12-descriptor
featurisation. Old-versus-new changed both the featurisation AND the grouping, so that
comparison alone does not support the attribution. It is supported instead by the within-run
comparison in results/learning_curves_rebuilt.csv, where the Bemis-Murcko split is held fixed
and descriptors reach rho 0.393 against Morgan at 0.651 (n = 1,000). Entry 9 stands; its
reasoning is now stated on that basis.

ALSO DIFFERING between the old and rebuilt procedures: 300-400 trees against 200; five-fold
cross-validation inside each subsample against a single held-out test set; and an extrapolation
from a linear fit in log10(n), which is the "fitted trend" flagged in the author notes.

CONSEQUENCE. Manuscript section 2.9 rewritten; abstract, 3.6, 3.7, limitations and the Bemis
reference annotation corrected; a Butina 1999 reference added; a limitations paragraph added on
the two definitions. RESULTS.md section 5 relabelled. Error count raised to ten.


## 11 - 20-12-2026 - A modellability measure was captioned as internal consistency

`37_percentile.py` computes, for each compound set, the size-corrected Spearman correlation of
five-fold cross-validated predictions against measured pAct. That is a measure of how well a set
can be modelled. The manuscript's Figure 3(b) legend and Section 3.9, and `README.md` and
`RESULTS.md` section 7, described the plotted quantity as an "internal-consistency score".

WHAT IS TRUE. The human set does sit at the 97th percentile of 150 equally sized mushroom
subsamples, beating 146 of 150, at size-corrected rho +0.455 against a subsample mean of +0.051
(SD 0.217). Assay consistency is a plausible *explanation* for that ranking. It is not what the
ranking measures. Consistency is measured separately and independently, as compounds per source
paper: 4.4 for the human set against 1.3 for the mushroom literature.

*Cause:* the interpretation was written into the label. Found by reading the script rather than
the prose.

*Fix:* figure legend, Section 3.9, `README.md` and `RESULTS.md` section 7 all now name the
quantity as size-corrected cross-validated rho and keep consistency as the interpretation.


## 12 - 20-12-2026 - A published enrichment claim was contradicted before it had been read

Section 3.5 stated that the positive control's result "does not support the description of 2Y9X
as a surrogate with high enrichment capacity for human tyrosinase activity". That description is
Kang, Tong and Li, *ACS Omega* 2025;10(34):38922-38932 (doi:10.1021/acsomega.5c04807). The claim
was challenged before the basis for it had been established.

WHAT IS TRUE. The description rests on a retrospective ROC analysis separating 30 known hsTYR
actives from 1,600 DUD-E decoys, on which 2Y9X reached ROC 0.70, AUC 0.69, RIE 2.83. Our positive
control measured something different: enrichment factor at the top 20% of a graded potency
series, which did not exceed 1.01. The two measure different tasks on different compound sets and
are not in conflict.

WHY IT STILL MATTERS. Separating annotated actives from property-matched decoys is an easier
problem than ranking compounds by potency, and ranking is what a prospective programme needs,
since every molecule it considers is a candidate rather than a known negative. An AUC of 0.69 on
the first task does not license the second, and the second was not tested.

*Cause:* a claim quoted from an abstract-level reading and treated as refuted by a metric that
does not address it.

*Fix:* Section 3.5 rewritten to state both metrics and to make the inference, not the number, the
point of disagreement. Section 1 now reports what the analysis measured. The paper no longer
asserts a contradiction.


## 13 - 20-12-2026 - A consistency multiplier with no computation behind it

`README.md` and `RESULTS.md` section 7 reported "a multiplier of 8.2-8.5x" for the human set's
consistency advantage, and CORRECTIONS entry 6 attributed it to the corrected percentile
analysis.

WHAT IS TRUE. `37_percentile.py` prints twelve values: human raw and size-corrected rho, the
mushroom subsample mean, SD and 5th/95th percentiles for both, the percentile rank, the number of
draws beaten, and papers-per-compound for each set. It computes no multiplier. Its only divisions
compute compounds per paper. The papers-per-compound ratio is 4.4/1.3 = 3.4, not 8.2-8.5.

Nor would such a figure be meaningful. It could only be a ratio of mean Spearman coefficients,
and the denominator is the mean of a distribution centred near zero and spanning negative values
(+0.051, SD 0.217). A ratio taken against that is a ratio against noise, and rho is not on a
ratio scale in any case.

*Cause:* a derived figure written into the prose without being computed, and then given a
provenance in the corrections log.

*Fix:* removed from the manuscript, `README.md` and `RESULTS.md`; entry 6's attribution
corrected. The percentile, the draw counts and the papers-per-compound figures stand, as printed
by the script.

# Certifying a time-series anomaly ranking

Can the leader by mean file-level AUROC lose if several events start or end at different times? This release checks three distinct claims. A feasible shared labeling can refute a plan. A positive minimum over all such labelings certifies it. A proof against every smaller budget establishes its cost is minimal.

## Inspect one reversal

Use a fresh writable extraction directory, CPython 3.12 or later and the standard library. Run from the project root with assertions enabled.

~~~sh
python -I -S -B review/explain_failure.py --show 996
python -I -S -B run_checks.py
~~~

[One worked example](first-failure.md) shows how two possible extra confirmations differ. The [catalog](reversal-catalog.csv) lists the other cases. An event lock fixes its recorded endpoints. After a correction, update the ranking and solve again with verified intervals held fixed.

## What the checks establish

* **Fixed plans.** At a 20% boundary radius with warm-up removed, the additive rule accepted 1,052 eleven-event plans. Of those, 1,039 admit a reversal. These are overlapping plans on a fixed benchmark. Counts are not error probabilities. The rank-based check recomputes 5,840 local minima across eight settings. The enumeration writes two files under review/.
* **Minimum cost.** [The proof checker](review/check_proof.py) verifies 144 NAB decisions across eight settings and eighteen strict lead thresholds. At a positive finite cost it checks a common plan and rules out every cheaper plan. Each branch partitions local masks on one event. A leaf solves exact integer knapsack for a nonnegative weighting of rivals. Two lower bounds need branching. Negative controls alter the evidence and check rejection. See [proof.json](proof.json). The file named runs/D05/raw.jsonl contains rational local calculations.
* **Theory.** Theorem tests use constructed rankings and direct enumeration. Finite tests cannot prove the general reductions.
* **Design.** [The index](protocol/index.json) preserves 13 original Chinese design and amendment files with their local hashes. Dated entries and historical paths document earlier local work. They are not a public preregistration. Referenced private logs and datasets are omitted. The [resolution comparison](protocol/discretization-cert.md) is a separate retrospective check. The primary decision always uses a strict lead above zero.

To regenerate the exclusion trees from supplied candidate plans, install NumPy and SciPy in a separate environment. Versions tested in the study were NumPy 2.5.2 and SciPy 1.18.0. A linear program proposes weights. The checker accepts only exact evidence. Use a fresh directory for each regeneration.

~~~sh
python -I -B review/regenerate.py
python -I -S -B review/check_proof.py . regenerated.json
~~~

## Rebuild the 60-file panel

The offline checks above require no network or data download. This additional experiment needs the original [TSB-AD-U.zip](https://www.thedatum.org/datasets/TSB-AD-U.zip) and [TSB-AD-U-Eva.csv](https://raw.githubusercontent.com/thedatumorg/TSB-AD/2d7471eb05d94061bdb5ffbbc38741201124e9e9/Datasets/File_List/TSB-AD-U-Eva.csv) under external/tsb/ with those exact names. Review [source credits and terms](NOTICE.md) first. The scoring script checks both input digests. Use an extraction with no runs/Z01 through runs/Z05 directories. The detector environment used CPython 3.13.9, NumPy 2.3.5 and scikit-learn 1.7.2. Fit time and numerical results can depend on the platform. Each stage preserves existing runs and may stop at its resource limit.

~~~sh
python -I -B external/tsb/score.py Z01
python -I -B external/tsb/inventory.py Z02
python -I -B external/tsb/local.py Z03
python -I -B external/tsb/compare.py Z04
python -I -B review/make_tsb.py Z05
python -I -S -B review/check_tsb.py runs/Z05
python -I -S -B review/quantized.py runs/Z05/tsb.json resolution.csv
~~~

These are five local offline implementations of published methods, fitted before label evaluation. The 60 channels have 18 distinct label vectors. The panel is not 60 independent replications. The resolution check requires the exact reference digest and compares all 126 rows. In [resolution.csv](resolution.csv), lower and upper are confirmation costs, inf denotes no feasible cost under that bound, and additive_valid tests the actual chosen plan. Agreement of the two bounds settles the minimum even when both are infinite.

This release includes NAB proof examples and optional TSB reconstruction. It excludes the manuscript, raw records, original score files and industrial case-study tables. See [NOTICE.md](NOTICE.md).


## Verification update 1.0.1

The earlier guide referred to a counting check missing from the distribution.
The new [count audit](review/check_counts.py) starts from the public rational tables.
It enumerates both families of eleven-lock plans, finds the first non-win by
change count, and tests every possible additional lock under that cap and
again with no cap. It checks the stored sets of qualifying event IDs and the
exact leads at the preceding cap, the first failing cap and no cap.
The rank and endpoint checks remain separate. All checks use the same recorded
files, without claiming fresh evidence or an empirical probability of error.

The default suite now runs the counting audit and a second diagnostic of label
domains. For persistent outputs run the following commands in the release root.
Use new output directories.

~~~sh
python -I -S -B review/check_counts.py
python -I -S -B review/nab_domains.py nab_output
~~~

The latter computes three strict decisions per NAB setting. The ordered case
uses paired extrema from verified local tables. The free case keeps the
mandatory core and permits arbitrary binary labels within the remaining
envelope, shared across the two detectors in each comparison. A confirmed
event has zero radius. The interval case compares separate raw AUROC
extremes on the ordered domains. The two relaxations need not be ordered.
The JSON contains exact rational witnesses, per-rival gaps and exclusion
trees for cheaper budgets. The CSV rounds only for display. The first feasible
plan at a given budget can differ from another optimum.

After the optional TSB-AD-U steps through Z03, an additional diagnostic is available.

~~~sh
python -I -S -B review/smd_weights.py runs smd_output
~~~

This compares equal file weights with equal total weight per distinct nominal
label vector on the SMD subset. Files remain independently adjustable and locks
are charged per file event. The groups need not be independent incidents.
Both diagnostics are retrospective. Neither changes the original design or
requires downloading new inputs for the default suite. Do not upload the
optional external inputs or regenerated per-file records with a software copy.

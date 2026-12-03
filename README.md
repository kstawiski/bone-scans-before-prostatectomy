# Code and aggregate results

Bone scans before prostatectomy under a reimbursement rule that requires staging at every risk level. Version 1.0.3.

The repository holds analysis code and aggregate results only. It contains no patient-level rows, no patient identifiers, no dates of single men and no registry text. A median with its quartiles is given only for five or more men. The patient-level research database is restricted under institutional approval and cannot be shared.

## The study

A retrospective cohort of all 514 radical prostatectomies by one surgeon at two Polish hospitals between January 2024 and February 2026. The surgeon's registry holds free-text entries for the staging bone scan and for positron emission tomography (PET). Men at low or favourable intermediate risk by the European Association of Urology classification (292 men) are the group of interest; men at higher risk (196) are the comparison group, and 26 men could not be classified.

## Contents

- `ANALYSIS_PLAN.md`: the analysis plan with its six amendments and the reason for each.
- `scripts/ms9_analysis.py`: the whole analysis, run against the restricted database. It also reads one restricted per-man table of the clinical-record check, `source_check/pet_timing_record_check.csv`, which gives the timing of three registry PET entries. It writes `results/` and `tables/`.
- `scripts/ms9_figures.py`: Figures 1 and 2, drawn from `results/results.json` alone.
- `scripts/ms9_source_check.py`: counts from the clinical-record check (dates and order of bone scan and PET, stated reasons, staging of robot-assisted operations without a registry bone scan, whole-body magnetic resonance imaging, and the men in whom PET reported or suspected a skeletal metastasis). It reads four restricted per-man tables that hold study codes and days from the operation, and writes `results/source_check.json`.
- `scripts/maps/`: the class assigned to every distinct registry entry. Each entry appears as the SHA-256 hash of its normalised text (function `normalized_registry` in the analysis script), never as text.
  - `bone_scan_entry_classes.csv`: `NEG` no finding suggesting metastasis; `BEN` focus described as benign, stable or nonspecific; `EQV` equivocal; `FOC` focal uptake without a conclusion; `SUS` suspicious for metastasis. `EQV`, `FOC` and `SUS` count as abnormal. `NOENTRY`, `NORESULT` and `NOTDONE` mark an empty entry or a placeholder for none, an entry without a result and a scan stated as not performed; none of them counts as a bone scan.
  - `pet_entry_classes.csv`: PET is keyed on two registry cells, the PET entry (`cell_sha256`) and the list of foci (`foci_sha256`, empty when the registry lists none). `pet_result` classes the entry as `NEG`, `POS`, `NARR` (described in words), `UNCLEAR`, `NORESULT` or `NOENTRY`. `skeletal_class` is `0` no skeletal lesion, `1` equivocal skeletal lesion, `2` skeletal metastasis reported or suspected, `NA` no result recorded, and empty when there is no PET entry. `tracer_in_cell` names a tracer written in the entry; the analysis takes the tracer from the database and does not read this column.
- `results/results.json`: every estimate, denominator, interval and internal check under a stable key. The numbered CSV files give the same values by topic, `results/eau_risk_rebuilt_vs_stored.csv` cross-tabulates the stored risk group against the one rebuilt by the code, and `results/CURRENT_RESULTS.md` is a readable summary written by the code.
- `results/source_check.json`: the counts of the clinical-record check.
- `results/environment.json`: package versions and the SHA-256 hash of the database release.
- `tables/`: tables written by the analysis. Tables 1 to 3 describe the cohort, imaging by risk group and PET by bone-scan finding. Tables S1 to S6 give the class counts, the recalculations under other definitions, the model of an abnormal scan, the course after the scan, documented scans of 2021 to 2023 and the comparison with the stored classification of the bone-scan result. The article prints only part of them.
- `article/`: the four tables as printed in the article. `table_cells.csv` gives the key in `results/results.json` behind every body cell of those tables, and `reported_numbers.csv` the key behind every study number in the text. A source written with `+` is the sum of the stored counts it names, and a key that begins with `source_check/` refers to `results/source_check.json`. The group sizes in the table headings are the `men` and bone-scan counts of the same groups.
- `figures/`: Figures 1 and 2 as PDF and PNG.

## Definitions

Risk groups come from the highest preoperative prostate-specific antigen value, the biopsy grade group and the clinical stage. Men without a recorded clinical stage count at higher risk when their grade group or PSA places them there whatever the stage. A bone scan is counted when its registry entry gives a result. A registry PET entry is counted unless the examination it describes followed the operation; the database dates one PET per man, and where its label described another PET than the registry entry, the clinical-record check gives the timing (plan, Amendment 6). Proportions in `results/results.json` carry Wilson 95% confidence intervals and differences between proportions Newcombe intervals; `results/source_check.json` gives counts and percentages. Quartiles use linear interpolation. The plan gives the definitions and the recalculations under other definitions; where the code is more specific, for example in the stage rules of the rebuilt risk group, the men who enter the logistic model or the agreement statistic, the code governs.

## Environment

Python 3.14.10 with duckdb 2.0.1, NumPy 2.5.5, pandas 3.1.1, SciPy 1.18.1, statsmodels 0.15.0, Matplotlib 3.11.2 and Pillow 13.0.0.

## Reproduction

With access to the restricted database and the restricted tables in `source_check/`:

```sh
python scripts/ms9_analysis.py --database PATH/analysis.duckdb --out .
python scripts/ms9_source_check.py
python scripts/ms9_figures.py --out .
```

The analysis stops when one of its required checks does not hold. Optional checks are recorded and do not stop the run; two of them, on the surgeon's code, are not met because that column is empty in the database release. Without the database, `scripts/ms9_figures.py --out .` rebuilds both figures from `results/results.json` (it also writes TIFF copies), and the numbers of the article can be traced through `article/reported_numbers.csv` and `article/table_cells.csv`.

## Licence

MIT, see `LICENSE`.

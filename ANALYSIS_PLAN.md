# Analysis plan: skeletal staging imaging before radical prostatectomy

Written on 2 December 2026 after an exploratory examination of the database release. The exploration was open;
this plan fixes what the article reports. Six amendments of the same day follow the plan, each with its reason.
Where the code is more specific than the plan, the code governs. Reporting guideline: STROBE (cohort).

## Question

Publicly funded robot-assisted radical prostatectomy in Poland requires distant metastases to be excluded by a
negative bone scan or whole-body MRI in every man, whatever his risk (Regulation of the Minister of Health of
25 January 2022, Dz.U. 2022 item 245, annex 4 item 58, in force 1 April 2022). European guidelines recommend no
staging imaging at low and favourable intermediate risk.

**In men operated under this rule, how often was the skeleton imaged at each risk level, what did the bone scans
show, what further imaging went with an abnormal scan, and how often did imaging report a skeletal metastasis?**

The answer the paper states is for men at low and favourable intermediate risk; men at higher risk are the
comparison within the same series.

## Cohort

- Source: prostatectomy analysis database, release 1.1 of 4 September 2026 (`analysis.duckdb`, restricted),
  table `patient_wide`, `country = 'Poland'`, joined one-to-one to `clinical_domains_safe`.
- Main cohort: every prostatectomy by one surgeon at the two hospitals with `surgery_date >= 2024-01-01`
  (514 operations, January 2024 to February 2026). This is the period in which the surgical registry holds a
  bone-scan field and a PET field for every operation.
- Earlier operations (2021–2023, 324) had no such registry field; scans are known only when a clinical document
  mentions them. They are described in one supplementary table and take no part in any estimate.
- The United States arm is excluded: scan status was not assessed for 564 of 659 men.
- No exclusions inside the main cohort. Laparoscopic operations (29) stay in; a sensitivity analysis keeps
  robot-assisted operations only.

## Definitions

| Item | Definition | Source |
|---|---|---|
| Risk group | EAU group stored in the release (`eau_risk`): low, favourable intermediate, unfavourable intermediate, high, locally advanced; missing = not classifiable | `patient_wide.eau_risk` |
| Stratum A | low or favourable intermediate risk | derived |
| Stratum B | unfavourable intermediate, high or locally advanced | derived |
| Strict low risk (sensitivity) | PSA < 10 ng/mL, biopsy Grade Group 1, cT1c or cT2a | `psa_preop`, `biopsy_isup`, `clinical_t_norm` |
| Bone scan performed | `bone_scan_performed_state = 'performed'` (registry entry, or another clinical record when the registry cell is empty) | release |
| Registry-recorded bone scan | registry cell of class NEG, BEN, EQV, FOC or SUS | `bone_scan_performed_source_text` through `scripts/maps/bone_scan_entry_classes.csv` |
| Bone-scan finding | NEG no finding suggesting metastasis; BEN negative conclusion with a focus described as benign, stable or nonspecific; EQV focus of uncertain nature or verification requested; FOC focal uptake recorded without a conclusion; SUS suspicious for metastasis | same map |
| Abnormal bone scan (primary) | EQV, FOC or SUS | derived |
| PET performed | `pet_performed_state = 'performed'` | release |
| PET in the registry | registry PET cell with an entry (result class NEG, POS, NARR, UNCLEAR or NORESULT) | `psma_pet_performed_source_text`, `pet_lesion_count_source_text` through `scripts/maps/pet_entry_classes.csv` |
| Skeletal result of PET | 0 no skeletal finding; 1 equivocal skeletal finding; 2 skeletal metastasis reported or suspected; NA no result recorded | same map (keyed on the pair of PET cell and foci cell) |
| Tracer | `pet_tracer_norm` grouped to PSMA, choline, other or unknown | release |
| Interval to surgery | days from `psa_preop_diagnostic_date` to `surgery_date` | release |
| PSA persistence | `psa_persistence_nccn` among `psa_persistence_nccn_assessable_release` | release |

Text normalisation before hashing: the function `normalized_registry` in
`scripts/ms9_analysis.py` (NFKC, date, name and long-number redaction, whitespace collapse, casefold, punctuation
spacing), then SHA-256 of the UTF-8 string. The maps hold hashes and
classes only; registry text never enters a result file, a table or the code.
Wording rule behind the maps: a finding is suspicious when the entry names metastasis or malignancy as present or
possible, or calls the lesion suspicious; equivocal when it calls the finding ambiguous or of uncertain cause, asks
for verification, follow-up or further diagnostics, weighs a benign against a metastatic cause, or combines
"ambiguous" with "suspicious"; an explicit negative statement about bone overrides a listed focus.

## Analyses

Every proportion carries its numerator, denominator and Wilson 95% interval. Differences of proportions carry
Newcombe hybrid-score intervals. Medians carry interquartile ranges; a difference of medians carries a bootstrap
percentile interval (2,000 resamples, seed 20261202). The study is descriptive: no primary hypothesis test, no
imputation, missing values shown as their own category.

1. **Cohort description** by stratum A, stratum B and not classifiable: age, PSA, biopsy Grade Group, clinical T,
   hospital, platform, year.
2. **Imaging pattern** by risk group and by stratum: bone scan only, bone scan and PET, PET only, neither.
   Bone scan performed by risk group, hospital, year and platform. Logistic model of bone scan performed on
   stratum (A against B), hospital and year.
3. **Bone-scan findings** among registry-recorded scans, by risk group and stratum: the five classes and the share
   abnormal. Logistic model of an abnormal finding on age (per 5 years), stratum, hospital and year.
4. **What went with the scan result**: PET performed after an abnormal against a normal (NEG or BEN) scan, overall
   and within stratum A, with the difference; tracer; skeletal result of PET by bone-scan class.
5. **Skeletal metastasis reported or suspected on any imaging** (bone-scan class SUS; PET skeletal class 2), by
   risk group, with what the other modality showed in the same man.
6. **Per 100 men of stratum A**: bone scans, abnormal scans, PET examinations, equivocal and suspicious skeletal
   results on PET. Counts of examinations in stratum A for the cost paragraph; unit costs come from
   `scripts/params/tariffs.csv` if that file exists, otherwise no cost is computed.
7. **Course of men with an abnormal against a normal scan** (secondary): interval from the diagnostic PSA test to
   surgery; PSA persistence; pathological node status. Each with the number of men who have the value.
8. **Supplement, 2021–2023**: documented bone scans by hospital and year, with the result classes of the release
   (`bone_scan_result_safe`), for description only.

Sensitivity analyses (each repeats analyses 2 to 4 for stratum A):
a. strict low risk instead of stratum A; b. robot-assisted operations only; c. bone scan counted only when the
registry records it; d. abnormal scan without class FOC; e. abnormal scan by either the registry class or the
release's reviewed-report class (`bone_scan_result_safe` indeterminate or suspicious); f. PET counted only when
the registry records it and `baseline_pet_scan_timing` is not `postoperative`.

Checks inside the code (the run fails when one does not hold): 514 men in the main cohort; every registry string
has a map entry; class totals equal 366 NEG, 8 BEN, 53 EQV, 17 FOC, 12 SUS, 56 no entry, 1 no result, 1 not
performed; 469 bone scans by the release state; 187 PET by the release state; one row per man after each join.

## Outputs

- `results/` aggregate tables as CSV plus `results/results.json` holding every number the manuscript may quote,
  each under a stable key; `results/environment.json` with package versions.
- `tables/` Table 1 to 3 and supplementary tables as CSV; `figures/` Figure 1 (imaging pattern by risk group) and
  Figure 2 (men of stratum A from scan to result), PDF and PNG at 300 dpi.
- `CURRENT_RESULTS.md` written by the code from `results/results.json`; no number typed by hand.
- Aggregate counts only. No row-level value, date or registry text leaves the secure analysis host.

## What this study cannot show

Men whose staging found metastases and who were not operated are outside the registry, so the yield of imaging
among all candidates for surgery is not estimable. Dates of bone scans and of most PET examinations are not
recorded, so the order of the two examinations is inferred from their association, not observed. Verification of
a bone-scan focus by radiography, CT or MRI is not recorded.

## Amendment 1 (2 December 2026, after the first run)

Reason: the first run showed that the release's PET state includes examinations known only from other records, of
which 16 of 187 (8 of 78 at low or favourable intermediate risk) are dated after the operation and others carry no
date. Such PET is not staging. The registry is the record made for the operation, so the primary definitions now use
the registry alone; the first run's definitions become a sensitivity analysis. Every estimate moves towards fewer
examinations.

- Bone scan (primary): registry entry of class NEG, BEN, EQV, FOC or SUS.
- PET (primary): registry PET entry with a result class or NORESULT whose `baseline_pet_scan_timing` is not
  `postoperative`.
- Sensitivity analyses: a strict low risk; b robot-assisted only; c examinations documented in the registry or any
  other record (release states, PET of any timing); d abnormal without FOC; e registry or reviewed-report class;
  g low or favourable intermediate risk without cT2c (high risk in EAU editions before 2025); h robot-assisted
  operations at the public hospital; i operations at the private hospital. The former f is the primary definition.
- The logistic model of bone scan performed is dropped (quasi-complete separation: every classified man of 2026 was
  scanned). The model of an abnormal finding stays.
- Main results are produced in parallel for men at low or favourable intermediate risk, men at higher risk and men
  whose risk is not classifiable, with the difference between the first two groups.
- Cost: no tariff file; no cost is computed (no national price per point exists).

## Amendment 2 (2 December 2026, after an independent recomputation)

Sensitivity d: focal uptake without a conclusion counts with the normal scans, in the share of abnormal scans and
in the comparison of PET. Before, these scans were left out of the PET comparison. No other definition changes.

## Amendment 3 (2 December 2026, after internal review of the draft)

Reason: Table 1 showed men with grade group 3 to 5 among the men whose risk was "not classifiable". All 45 such men
lack a clinical stage, but 19 of them are at higher risk whatever their stage would be.

- Risk level `higher_stage_missing` ("higher risk, stage not recorded"): no stored risk group and grade group 3 to
  5, or highest preoperative PSA above 20 ng/ml, or grade group 2 with highest preoperative PSA 10 to 20 ng/ml.
  These men belong to the higher-risk group. The remaining men without a stage stay unclassified. The group of
  interest (low or favourable intermediate risk) is unchanged, because it needs a recorded stage.
- The audit that rebuilds the stored risk group uses the highest preoperative PSA and requires a recorded localised
  stage; it must reproduce the stored group in every man.
- Sensitivity c counts examinations documented in the registry or any other record, without PET coded as
  postoperative (most PET carries no date).
- Agreement between our classes and the stored classification is reported with Cohen's kappa beside the share.
- The interval from diagnostic PSA to surgery stays in the stored results and is not reported in the article:
  it does not answer its question.
- Correction to Amendment 1: stage cT2c was high risk in guideline editions before 2026, not before 2025.

## Amendment 4 (2 December 2026, after an independent recomputation of Amendment 3)

- One PSA variable: the strict low-risk subset (sensitivity a) and the PSA summary of the cohort use the highest
  preoperative PSA, as the risk groups do. Before, both used the single preoperative value, which put two men at
  favourable intermediate risk into the strict subset.
- The difference in bone scans between the two risk groups is also computed under the definitions of sensitivity c,
  because bone scans documented only outside the registry are more frequent at higher risk (10 against 3).

## Amendment 5 (2 December 2026, before the public release of the results)

A median with its quartiles is given only for five or more men, and a difference of medians only when both groups
have five or more, so that no single man's value can be derived from the published results. One summary is
affected (the interval from diagnostic PSA to surgery in two unclassified men with an abnormal scan); no reported
result changes.

## Amendment 6 (2 December 2026, clinical-record check)

Reason: the registry cannot show the order of bone scan and PET, why PET was ordered, how
men without a recorded bone scan were staged, whether whole-body MRI was used, and how a skeletal finding on PET was
assessed before surgery.

- Clinical-record check. For three groups of the main cohort the hospital and clinic records were read: the 82 men
  with an abnormal bone-scan entry, the men in whom PET reported or suspected a skeletal metastasis, and the 54
  robot-assisted operations without a registry bone scan. Recorded per man, only where a document states it: day of
  the last bone scan before the operation and day of PET (days from the operation), the order of the two, whether a
  note names the scan as the reason for PET, other imaging of the scan finding, the recorded reason for the scan,
  and for the third group whether a bone scan, a PET before the operation or whole-body MRI is documented.
  Each table was read twice from separately built dossiers, with language models as an aid, and every
  disagreement was settled in the documents.
- The per-man tables are study-coded and restricted (`source_check/`, not public); `scripts/ms9_source_check.py` writes the counts to
  `results/source_check.json`. The order is counted among men with an abnormal scan and a registry PET.
- The registry classes are unchanged. Where a scan report in the records concludes more or less than the registry
  entry, the class stays that of the entry and the report is described.
- Timing of PET. The database dates one PET per man, and its label `postoperative` excluded three registry PET
  entries from the primary analysis. The records of all three were read: in each the label describes another PET
  than the one the registry records, a later one in two men. Two registry entries match a PET dated before the operation
  and one matches no dated examination. `source_check/pet_timing_record_check.csv` holds the timing of the registry
  entry for these three men and the analysis applies it, so the three entries count as PET, in the primary analysis and in
  sensitivity c; the primary PET rule is otherwise unchanged and the timing audit keeps the label as stored. PET rises from 153 to 156 men (low or favourable intermediate risk 67 to 68, higher risk 81
  to 83) and the men in whom PET reported or suspected a skeletal metastasis from 3 to 4. Bone-scan counts, the
  abnormal scans and PET by scan finding at low or favourable intermediate risk do not change.
- The sentence on men per 100 (analysis 6) is no longer reported in the text; its counts stay in the results.

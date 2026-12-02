#!/usr/bin/env python3
"""Run the fixed manuscript 9 analysis, exporting only aggregate results."""

import argparse
import csv
from datetime import datetime, timezone
from decimal import Decimal, ROUND_HALF_UP
import hashlib
from importlib.metadata import version
import json
import math
from pathlib import Path
import platform
import re
from statistics import NormalDist
from tempfile import NamedTemporaryFile
from time import perf_counter
import unicodedata
import warnings

import duckdb
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from statsmodels.discrete.discrete_model import Logit
from statsmodels.tools.sm_exceptions import (
    ConvergenceWarning, HessianInversionWarning, PerfectSeparationError, PerfectSeparationWarning,
)


DATABASE = Path("analysis.duckdb")  # restricted database release 1.1; pass its location with --database
ROOT = Path(__file__).resolve().parent.parent
TIMING_CHECK = ROOT / "source_check" / "pet_timing_record_check.csv"  # restricted per-man table of the record check
SEED = 20261202
RESAMPLES = 2000
MIN_MEN_FOR_QUANTILES = 5  # below this, quartiles would give away single values
Z = NormalDist().inv_cdf(0.975)
MAIN_START = pd.Period("2024-01", freq="M")
MAIN_END = pd.Period("2026-02", freq="M")
EARLY_START = pd.Period("2021-01", freq="M")

STORED_RISK = (
    "low", "favourable_intermediate", "unfavourable_intermediate",
    "high", "locally_advanced", "not_classifiable",
)
RISK = (*STORED_RISK[:-1], "higher_stage_missing", STORED_RISK[-1])
STRATA = ("A", "B", "not_classifiable")
HIGHER_RISK_CRITERIA = (
    "grade_group_4_to_5_or_PSA_above_20", "grade_group_3", "grade_group_2_and_PSA_10_to_20",
)
BONE_DEFS = {
    "NEG": "No finding suggesting metastasis",
    "BEN": "Benign or nonspecific focus",
    "EQV": "Equivocal",
    "FOC": "Focal uptake without a conclusion",
    "SUS": "Suspicious for metastasis",
    "NOENTRY": "No bone scan recorded",
    "NORESULT": "No bone scan result recorded",
    "NOTDONE": "Bone scan stated as not performed",
}
BONE_RESULTS = ("NEG", "BEN", "EQV", "FOC", "SUS")
ABNORMAL = ("EQV", "FOC", "SUS")
NORMAL = ("NEG", "BEN")
SAFE_DEFS = {
    "no_osseous_metastatic_disease_reported": "Negative",
    "no_definite_metastatic_disease_reported": "Qualified negative",
    "indeterminate": "Indeterminate",
    "osseous_metastatic_disease_suspected_or_present": "Suspicious or present",
    "documented_unclassified": "Finding could not be categorised",
    "not_documented": "Not documented",
    "not_performed": "Stated not performed",
    "missing": "Missing",
}
SAFE_VALUES = tuple(SAFE_DEFS)
SAFE_CLASSIFIED = SAFE_VALUES[:4]
SAFE_ABNORMAL = SAFE_CLASSIFIED[2:]
PET_ENTRIES = ("NEG", "POS", "NARR", "UNCLEAR", "NORESULT")
PET_REPORT_DEFS = {
    "NEG": "Negative",
    "POS": "Positive",
    "NARR": "Narrative result",
    "UNCLEAR": "No clear interpretation",
    "NORESULT": "No result recorded",
    "NOENTRY": "No PET recorded",
}
SKELETAL_DEFS = {
    "0": "No skeletal lesion",
    "1": "Equivocal skeletal lesion",
    "2": "Skeletal metastasis reported or suspected",
    "NA": "No result recorded",
    "no_registry_entry": "No PET entry with a skeletal result",
}
SKELETAL_KNOWN = ("0", "1", "2")
TRACER = {
    "psma_unspecified": "PSMA", "psma_ga68": "PSMA",
    "choline_unspecified": "choline", "choline_11c": "choline", "choline_18f": "choline",
    "fdg": "other",
}
TRACERS = ("PSMA", "choline", "other", "unknown")
HOSPITAL_CODES = {"Bełchatów": "public_hospital", "Salve Medica": "private_hospital"}
CENTRES = tuple(HOSPITAL_CODES.values())
HOSPITAL_LABELS = dict(zip(CENTRES, ("Public hospital", "Private hospital"), strict=True))
PLATFORMS = ("da Vinci", "Versius", "Laparoscopic")
CLINICAL_T = (
    "cT1", "cT1a", "cT1b", "cT1c", "cT2", "cT2a", "cT2b", "cT2c",
    "cT3", "cT3a", "cT3b", "cT4", "missing",
)
CLINICAL_T_LOCALISED = CLINICAL_T[:8]
CLINICAL_T_ADVANCED = CLINICAL_T[8:-1]
YEARS = ("2024", "2025", "2026")
EARLY_YEARS = ("2021", "2022", "2023")
PATTERNS = ("bone_scan_only", "bone_scan_and_pet", "pet_only", "neither")
ANALYSES = {
    "cohort": "1. Cohort description",
    "imaging": "2. Imaging pattern and bone scan performed",
    "bone_scan": "3. Bone-scan findings",
    "pet_with_bone_scan": "4. PET by bone-scan finding",
    "skeletal_metastasis": "5. Skeletal metastasis reported or suspected",
    "stratum_A_per_100": "6. Imaging and skeletal findings per 100 men at low or favourable intermediate risk",
    "course": "7. Clinical course by bone-scan finding",
    "earlier_period": "8. Documented bone scans in 2021–2023",
    "sensitivity": "Sensitivity analyses",
    "class_counts": "Scan findings and report comparison",
    "checks": "Internal checks and independent anchors",
    "eau_risk_check": "Stored and rebuilt EAU risk groups",
}


MONTH = (
    r"stycz\w*|lut(?:ego|y)|mar(?:ca|zec)|kwiet\w*|maj(?:a)?|czerw\w*|lip(?:ca|iec)|"
    r"sierp\w*|wrze[śs]\w*|pa[źz]dzier\w*|listopad\w*|grud\w*|"
    r"jan(?:uary)?|feb(?:ruary)?|mar(?:ch)?|apr(?:il)?|may|jun(?:e)?|jul(?:y)?|"
    r"aug(?:ust)?|sep(?:t(?:ember)?)?|oct(?:ober)?|nov(?:ember)?|dec(?:ember)?"
)
DATE = re.compile(
    rf"(?ix)(?<!\w)(?:"
    rf"\d{{1,4}}\s*[./\-]\s*\d{{1,2}}\s*[./\-]\s*\d{{1,4}}|"
    rf"(?:19|20)\d{{2}}\s*[./\-]\s*\d{{1,2}}|\d{{1,2}}\s*[./\-]\s*(?:19|20)\d{{2}}|"
    rf"\d{{1,2}}[./\-]\d{{1,2}}(?=\s*r\b|\s*roku\b)|"
    rf"\d{{1,2}}(?:st|nd|rd|th)?\s+(?:{MONTH})(?:\s*,?\s*\d{{2,4}})?|"
    rf"(?:{MONTH})\s+\d{{1,2}}(?:st|nd|rd|th)?(?:\s*,?\s*\d{{2,4}})?|"
    rf"(?:{MONTH})\s+(?:19|20)\d{{2}}|(?:19|20)\d{{2}}(?:-\d{{2}})?)(?!\w)"
)
PERSON_LABEL = re.compile(
    r"(?i)\b(?:dr\.?|lek\.?|prof\.?|mgr\.?|pan(?:i)?|pacjent(?:ka)?"
    r"|nazwisko|imię)\s*[:.]?\s+(?-i:[A-ZĄĆĘŁŃÓŚŹŻ][a-ząćęłńóśźż]+)"
    r"(?:[ -]+(?-i:[A-ZĄĆĘŁŃÓŚŹŻ][a-ząćęłńóśźż]+|[A-ZĄĆĘŁŃÓŚŹŻ]\.)){0,2}"
)
IDENTIFIER = re.compile(r"(?<!\d)\d{7,}(?!\d)")
# Additional literal substitutions can be verified against the redacted export.
EXTRA_REDACTIONS = {}


def normalized_registry(value):
    if not isinstance(value, str) or not value:
        return None
    s = unicodedata.normalize("NFKC", value)
    s = DATE.sub("[removed]", s)
    s = PERSON_LABEL.sub("[removed]", s)
    s = IDENTIFIER.sub("[removed]", s)
    s = re.sub(r"\s+", " ", s.strip()).casefold()
    s = re.sub(r"\s*([,;:!?])\s*", r"\1 ", s).strip(" .")
    for original, replacement in EXTRA_REDACTIONS.items():
        s = s.replace(original, replacement)
    return s


JOIN_COUNTS_SQL = """
    SELECT count(*) AS rows, count(DISTINCT p.master_patient_id) AS distinct_men,
           count(s.master_patient_id) AS matched_rows
    FROM patient_wide p
    LEFT JOIN clinical_domains_safe s USING (master_patient_id)
    WHERE p.country = 'Poland'
"""

COHORT_SQL = """
    SELECT p.master_patient_id AS man,
           date_trunc('month', p.surgery_date) AS surgery_month,
           extract(year FROM p.surgery_date)::INTEGER AS year,
           nullif(trim(p.eau_risk), '') AS risk,
           p.age, p.psa_preop, p.biopsy_isup,
           coalesce(try_cast(p.psa_preop_max AS DOUBLE), try_cast(p.psa_preop AS DOUBLE)) AS highest_psa,
           nullif(trim(p.clinical_t_norm), '') AS clinical_t,
           lower(nullif(trim(p.clinical_n), '')) AS clinical_n,
           nullif(trim(p.operation_centre), '') AS hospital,
           nullif(trim(p.platform), '') AS platform,
           coalesce(p.approach = 'robotic', false) AS robotic,
           coalesce(p.approach = 'laparoscopic', false) AS laparoscopic,
           coalesce(p.bone_scan_performed_state = 'performed', false) AS release_bone,
           coalesce(p.pet_performed_state = 'performed', false) AS release_pet,
           p.bone_scan_performed_source_text AS bone_cell,
           p.psma_pet_performed_source_text AS pet_cell,
           p.pet_lesion_count_source_text AS foci_cell,
           nullif(trim(s.bone_scan_result_safe), '') AS safe_result,
           nullif(trim(p.pet_tracer_norm), '') AS tracer_code,
           nullif(trim(p.baseline_pet_scan_timing), '') AS pet_timing,
           coalesce(p.psa_persistence_nccn_assessable_release, false) AS persistence_assessable,
           p.psa_persistence_nccn AS persistence,
           nullif(trim(p.pN), '') AS pn,
           CASE WHEN p.psa_preop_diagnostic_date_precision = 'day'
                THEN date_diff('day', try_cast(p.psa_preop_diagnostic_date AS DATE), p.surgery_date)
           END AS interval_days,
           nullif(trim(p.psa_preop_diagnostic_date_precision), '') AS diagnostic_psa_date_precision
    FROM patient_wide p
    LEFT JOIN clinical_domains_safe s USING (master_patient_id)
    WHERE p.country = 'Poland'
    ORDER BY p.master_patient_id
"""

def record_checked_timing(late, men, checks):
    """Timing of the registry PET where the clinical records show that the database label describes another PET.

    The database dates one PET per man. The clinical-record check read every registry PET entry that the database
    labels postoperative; the restricted table gives the timing of the examination the registry entry describes.
    """
    with TIMING_CHECK.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    table = {row["master_patient_id"]: row["registry_pet_timing"] for row in rows}
    if len(table) != len(rows) or not set(table.values()) <= {"preoperative", "postoperative", "undated_or_unanchored"}:
        raise ValueError("PET timing table has duplicate men or an unknown timing")
    labelled = late.registry_pet & late.pet_timing.eq("postoperative").fillna(False)
    check(checks, "registry_PET_labelled_postoperative_by_database", int(labelled.sum()), 3)
    check(checks, "registry_PET_labelled_postoperative_not_in_record_check",
          int((labelled & ~men.isin(table)).sum()), 0)
    check(checks, "record_check_rows_outside_labelled_men", len(set(table) - set(men.loc[labelled])), 0)
    checked = men.map(table)
    timing = late.pet_timing.mask(labelled & checked.notna(), checked)
    check(checks, "registry_PET_timing_changed_by_record_check",
          int((labelled & checked.notna() & checked.ne("postoperative")).sum()), 3)
    return timing


# Registry result and tracer are intentionally separate inputs. The tracer in
# the release defines the tracer analysis, even when the registry cell differs.
def registry_hash(value):
    normalized = normalized_registry(value)
    return hashlib.sha256(normalized.encode("utf-8")).hexdigest() if normalized is not None else ""


def load_maps(checks):
    bone_map = {}
    pet_map = {}
    duplicate_keys = 0
    for name, key_fields, value_fields, lookup in (
        ("bone_scan_entry_classes.csv", ("sha256",), ("class",), bone_map),
        ("pet_entry_classes.csv", ("cell_sha256", "foci_sha256"),
         ("pet_result", "skeletal_class"), pet_map),
    ):
        with (ROOT / "scripts" / "maps" / name).open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                key = tuple(row[column] for column in key_fields)
                value = tuple(row[column] for column in value_fields)
                duplicate_keys += key in lookup
                lookup[key] = value[0] if len(value) == 1 else value
    check(checks, "duplicate_map_keys", duplicate_keys, 0)
    invalid_bone = len(set(bone_map.values()) - set(BONE_DEFS))
    check(checks, "invalid_bone_map_classes", invalid_bone, 0)
    invalid_pet = 0
    for pet_class, skeletal in pet_map.values():
        valid = (
            (pet_class == "NOENTRY" and skeletal == "")
            or (pet_class == "NORESULT" and skeletal == "NA")
            or (pet_class in PET_ENTRIES[:-1] and skeletal in SKELETAL_KNOWN)
        )
        invalid_pet += not valid
    check(checks, "invalid_PET_map_pairs", invalid_pet, 0)
    return bone_map, pet_map


def check(checks, name, observed, expected, *, required=True):
    matches = observed == expected
    checks[name] = {
        "status": "held" if matches else "differs",
        "observed": observed,
        "expected": expected,
    }
    if required:
        assert matches, f"{name}: observed {observed}, expected {expected}"


def label_field(values, allowed, field, missing="missing"):
    labels = values.fillna(missing).astype(str)
    invalid = int((~labels.isin(allowed)).sum())
    assert invalid == 0, f"{field}: {invalid} values outside the coded categories"
    return labels


def prepare_data(database, checks):
    bone_map, pet_map = load_maps(checks)
    with duckdb.connect(str(database), read_only=True, config={"threads": "1"}) as connection:
        source_rows, source_men = connection.execute("""
            SELECT count(*), count(DISTINCT master_patient_id)
            FROM patient_wide WHERE country = 'Poland'
        """).fetchone()
        join_rows, join_men, join_matches = connection.execute(JOIN_COUNTS_SQL).fetchone()
        usa_total, usa_unassessed = connection.execute("""
            SELECT count(*), count_if(bone_scan_performed_state = 'not_assessed')
            FROM patient_wide WHERE country = 'United States'
        """).fetchone()
        surgeons, surgeon_missing = connection.execute("""
            SELECT count(DISTINCT nullif(trim(analysis_surgeon_code), '')),
                   count_if(nullif(trim(analysis_surgeon_code), '') IS NULL)
            FROM patient_wide WHERE country = 'Poland' AND date_trunc('month', surgery_date) >= ?
        """, [MAIN_START.start_time.date()]).fetchone()
        data = connection.execute(COHORT_SQL).df()

    check(checks, "patient_wide_one_row_per_Polish_man", source_rows - source_men, 0)
    check(checks, "joined_row_count_matches_source", join_rows, source_rows)
    check(checks, "joined_rows_one_per_man", join_rows - join_men, 0)
    check(checks, "joined_rows_without_safe_record", join_rows - join_matches, 0)
    check(checks, "loaded_rows_match_join", len(data), join_rows)
    check(checks, "US_arm_count", usa_total, 659, required=False)
    check(checks, "US_arm_unassessed_scan_count", usa_unassessed, 564, required=False)

    men = data.pop("man")
    months = data.pop("surgery_month").dt.to_period("M")
    main_months = months.ge(MAIN_START)
    late = data.loc[main_months].copy()
    earlier = data.loc[months.ge(EARLY_START) & months.lt(MAIN_START)].copy()
    check(checks, "main_cohort_men", len(late), 514)
    check(checks, "main_cohort_missing_highest_PSA", int((~np.isfinite(late.highest_psa)).sum()), 0)
    check(checks, "earlier_cohort_men", len(earlier), 324, required=False)
    check(checks, "Polish_operations_outside_both_periods", len(data) - len(late) - len(earlier), 0,
          required=False)
    check(checks, "main_operations_before_start_month", int(months.loc[late.index].lt(MAIN_START).sum()), 0)
    check(checks, "last_main_operation_month", str(months.loc[late.index].max()), str(MAIN_END))
    check(checks, "main_cohort_hospitals", int(late.hospital.nunique()), 2, required=False)
    check(checks, "main_cohort_analysis_surgeons", surgeons, 1, required=False)
    check(checks, "main_cohort_missing_analysis_surgeon", surgeon_missing, 0, required=False)
    if not surgeons:
        checks["main_cohort_analysis_surgeons"]["status"] = "unverifiable"
    check(checks, "main_laparoscopic_operations", int(late.laparoscopic.sum()), 29, required=False)

    for col in ("bone_cell", "pet_cell", "foci_cell"):
        check(checks, f"earlier_nonempty_{col}_rows",
              int(earlier[col].fillna("").ne("").sum()), 0, required=False)
    earlier = earlier.drop(columns=["bone_cell", "pet_cell", "foci_cell"])

    bone_keys = late.pop("bone_cell").map(registry_hash)
    pet_keys = late.pop("pet_cell").map(registry_hash)
    foci_keys = late.pop("foci_cell").map(registry_hash)
    bone_classes = [bone_map.get((key,)) if key else "NOENTRY" for key in bone_keys]
    pet_classes = [
        pet_map.get((pet_key, foci_key)) if pet_key else ("NOENTRY", "")
        for pet_key, foci_key in zip(pet_keys, foci_keys, strict=True)
    ]
    check(checks, "unmapped_bone_registry_rows", bone_classes.count(None), 0)
    check(checks, "unmapped_PET_registry_rows", pet_classes.count(None), 0)
    check(checks, "foci_without_PET_cell", int((pet_keys.eq("") & foci_keys.ne("")).sum()), 0,
          required=False)
    late["bone_class"] = bone_classes
    late["pet_class"] = [result for result, _ in pet_classes]
    late["mapped_pet_skeletal"] = [skeletal or "no_registry_entry" for _, skeletal in pet_classes]
    late["registry_bone"] = late.bone_class.isin(BONE_RESULTS)
    late["registry_pet"] = late.pet_class.isin(PET_ENTRIES)

    check(checks, "registry_bone_class_totals",
          {level: int(late.bone_class.eq(level).sum()) for level in BONE_DEFS},
          dict(zip(BONE_DEFS, (366, 8, 53, 17, 12, 56, 1, 1), strict=True)))
    check(checks, "release_bone_scans", int(late.release_bone.sum()), 469)
    check(checks, "release_PET", int(late.release_pet.sum()), 187)

    for frame, years in ((late, YEARS), (earlier, EARLY_YEARS)):
        frame["year"] = label_field(frame.year.astype("Int64"), (*years, "missing"), "surgery year")
        hospital = label_field(frame.hospital, (*HOSPITAL_CODES, "missing"), "operation centre")
        frame["hospital"] = hospital.replace(HOSPITAL_CODES)
        frame["safe_result"] = label_field(frame.safe_result, SAFE_VALUES, "reviewed scan result")
    late["platform"] = label_field(late.platform, (*PLATFORMS, "missing"), "surgical platform")
    late["clinical_t"] = label_field(late.clinical_t, CLINICAL_T, "clinical T")
    late["clinical_n"] = label_field(late.clinical_n, ("cn0", "cn1", "cnx", "missing"), "clinical N")
    late["grade"] = label_field(late.biopsy_isup.astype("Int64"), ("1", "2", "3", "4", "5", "missing"),
                                "biopsy Grade Group")
    late["stored_risk"] = label_field(late.risk, STORED_RISK, "EAU risk", missing="not_classifiable")
    missing = late.risk.isna()
    late["higher_stage_missing_criterion"] = np.select(
        [
            missing & high_risk_criterion(late),
            missing & late.grade.eq("3"),
            missing & late.grade.eq("2") & late.highest_psa.between(10, 20, inclusive="both"),
        ],
        HIGHER_RISK_CRITERIA, default="",
    )
    late["risk"] = late.stored_risk.mask(late.higher_stage_missing_criterion.ne(""), "higher_stage_missing")
    late["stratum"] = np.select(
        [late.risk.isin(RISK[:2]), late.risk.isin(RISK[2:-1])], ["A", "B"], default="not_classifiable",
    )
    late["pn"] = label_field(late.pn, ("pN0", "pN1", "pNX", "missing"), "pathological node status")
    late["tracer"] = late.tracer_code.map(TRACER).where(late.tracer_code.isin(TRACER), "other")
    late.loc[late.tracer_code.isna(), "tracer"] = "unknown"
    late["strict_low"] = (
        late.highest_psa.lt(10) & late.biopsy_isup.eq(1) & late.clinical_t.isin(("cT1c", "cT2a"))
    ).fillna(False)
    late["abnormal"] = late.bone_class.isin(ABNORMAL)
    late["normal"] = late.bone_class.isin(NORMAL)
    late["bone"] = late.registry_bone
    late["pet_timing_database"] = late.pet_timing  # the label as stored, kept for the timing audit
    late["pet_timing"] = record_checked_timing(late, men.loc[late.index], checks)
    late["pet"] = late.registry_pet & ~late.pet_timing.eq("postoperative").fillna(False)
    late["pet_skeletal"] = late.mapped_pet_skeletal.where(late.pet, "no_registry_entry")
    return late, earlier, (int(usa_unassessed), int(usa_total))


def precise(value, digits=6):
    return round(float(value), digits) if value is not None else None


def half_up(value, digits):
    """Decimal rounding with ties away from zero, as the manuscript tables print values."""
    quantum = Decimal(1).scaleb(-digits)
    return float(Decimal(repr(float(value))).quantize(quantum, rounding=ROUND_HALF_UP))


def wilson(n, total):
    fraction = n / total
    adjustment = Z**2 / total
    midpoint = (fraction + adjustment / 2) / (1 + adjustment)
    margin = Z * math.sqrt((fraction * (1 - fraction) + adjustment / 4) / total) / (1 + adjustment)
    return max(0.0, midpoint - margin), min(1.0, midpoint + margin)


def proportion(n, total):
    n, total = int(n), int(total)
    assert 0 <= n <= total
    if total == 0:
        return {"n": n, "N": total, "pct": None, "ci_low": None, "ci_high": None}
    low, high = wilson(n, total)
    return {"n": n, "N": total, "pct": precise(100 * n / total),
            "ci_low": precise(100 * low), "ci_high": precise(100 * high)}


def fraction(mask):
    return proportion(mask.sum(), len(mask))


def difference(first, second):
    """Newcombe method 10, combining Wilson distances without continuity correction."""
    n1, n0 = int(first.sum()), int(second.sum())
    N1, N0 = len(first), len(second)
    output = {"n_1": n1, "N_1": N1, "n_0": n0, "N_0": N0}
    if not N1 or not N0:
        return output | {"difference_pp": None, "ci_low": None, "ci_high": None}
    p1, p0 = n1 / N1, n0 / N0
    lo1, hi1 = wilson(n1, N1)
    lo0, hi0 = wilson(n0, N0)
    estimate = p1 - p0
    low = estimate - math.hypot(p1 - lo1, hi0 - p0)
    high = estimate + math.hypot(hi1 - p1, p0 - lo0)
    return output | {"difference_pp": precise(100 * estimate),
                     "ci_low": precise(100 * max(-1, low)), "ci_high": precise(100 * min(1, high))}


def numbers(values):
    array = values.to_numpy(dtype=float, na_value=np.nan)
    return array[np.isfinite(array)]


def median_iqr(values, *, digits=6):
    observed = numbers(values)
    shown = len(observed) >= MIN_MEN_FOR_QUANTILES
    q1, median, q3 = np.quantile(observed, [0.25, 0.5, 0.75]) if shown else [None] * 3
    return {"N": len(observed), "cohort_N": len(values), "missing": len(values) - len(observed),
            "median": precise(median, digits), "q1": precise(q1, digits), "q3": precise(q3, digits)}


def median_difference(first, second):
    a, b = numbers(first), numbers(second)
    report = {"N_1": len(a), "N_0": len(b), "resamples": RESAMPLES, "seed": SEED}
    if min(len(a), len(b)) < MIN_MEN_FOR_QUANTILES:
        return report | {"difference_days": None, "ci_low": None, "ci_high": None}
    rng = np.random.default_rng(SEED)
    draw_a = np.median(rng.choice(a, size=(RESAMPLES, len(a)), replace=True), axis=1)
    draw_b = np.median(rng.choice(b, size=(RESAMPLES, len(b)), replace=True), axis=1)
    low, high = np.quantile(draw_a - draw_b, [0.025, 0.975])
    return report | {"difference_days": precise(np.median(a) - np.median(b)),
                     "ci_low": precise(low), "ci_high": precise(high)}


def distribution(values, levels):
    counts = values.value_counts()
    return {str(level): proportion(counts.get(level, 0), len(values)) for level in levels}


def partitions(data, column, levels):
    return {level: data.loc[data[column].eq(level)] for level in levels}


def reference_groups(data):
    return {"overall": data} | partitions(data, "stratum", STRATA)


def proportions_by(data, column, levels, outcome):
    return {level: fraction(part[outcome]) for level, part in partitions(data, column, levels).items()}


def cohort_description(data):
    return {"men": len(data), "age_years": median_iqr(data.age), "PSA_ng_mL": median_iqr(data.highest_psa),
            "age_missing": fraction(~np.isfinite(data.age.astype(float))),
            "PSA_missing": fraction(~np.isfinite(data.highest_psa)),
            "biopsy_grade_group": distribution(data.grade, ("1", "2", "3", "4", "5", "missing")),
            "clinical_T": distribution(data.clinical_t, CLINICAL_T),
            "hospital": distribution(data.hospital, (*CENTRES, "missing")),
            "platform": distribution(data.platform, (*PLATFORMS, "missing")),
            "surgery_year": distribution(data.year, (*YEARS, "missing"))}


def imaging_patterns(data):
    scan, pet = data.bone, data.pet
    return {"men": len(data), "bone_scan_performed": fraction(scan), "PET_performed": fraction(pet),
            "any_skeletal_imaging": fraction(scan | pet),
            "PET_among_men_without_bone_scan": fraction(pet.loc[~scan]),
            "pattern": {key: fraction(mask) for key, mask in zip(
                PATTERNS, (scan & ~pet, scan & pet, ~scan & pet, ~scan & ~pet), strict=True)}}


def bone_scan_by_setting(data):
    return {
        "bone_scan_by_hospital": proportions_by(data, "hospital", (*CENTRES, "missing"), "bone"),
        "bone_scan_by_year": proportions_by(data, "year", (*YEARS, "missing"), "bone"),
        "bone_scan_by_platform": proportions_by(data, "platform", (*PLATFORMS, "missing"), "bone"),
    }


def imaging_description(data, *, main=False):
    risk_levels = RISK if main else tuple(level for level in RISK if data.risk.eq(level).any())
    result = {
        "overall": imaging_patterns(data),
        "by_risk": {key: imaging_patterns(part)
                    for key, part in partitions(data, "risk", risk_levels).items()},
        **bone_scan_by_setting(data),
    }
    if main:
        result["by_stratum"] = {key: imaging_patterns(part) | bone_scan_by_setting(part)
                                 for key, part in partitions(data, "stratum", STRATA).items()}
    return result


def scan_findings(data):
    scanned = data.loc[data.registry_bone]
    return {"registry_recorded": fraction(data.registry_bone),
            "class": distribution(scanned.bone_class, BONE_RESULTS),
            "abnormal": fraction(scanned.abnormal),
            "normal": fraction(scanned.normal),
            "neither_abnormal_nor_normal": fraction(~(scanned.abnormal | scanned.normal))}


def scan_description(data, *, main=False):
    risk_levels = RISK if main else tuple(level for level in RISK if data.risk.eq(level).any())
    result = {"overall": scan_findings(data),
              "by_risk": {key: scan_findings(part)
                          for key, part in partitions(data, "risk", risk_levels).items()}}
    if main:
        result["by_stratum"] = {key: scan_findings(part)
                                for key, part in partitions(data, "stratum", STRATA).items()}
    return result


def pet_summary(data):
    pet = data.loc[data.pet]
    known = pet.loc[pet.pet_skeletal.isin(SKELETAL_KNOWN)]
    return {"PET_performed": fraction(data.pet),
            "PET_not_performed": fraction(~data.pet),
            "registry_PET_entry": fraction(pet.registry_pet),
            "tracer": distribution(pet.tracer, TRACERS),
            "skeletal_result": distribution(pet.pet_skeletal, tuple(SKELETAL_DEFS)),
            "skeletal_result_documented": fraction(pet.pet_skeletal.isin(SKELETAL_KNOWN)),
            "skeletal_result_unavailable": fraction(~pet.pet_skeletal.isin(SKELETAL_KNOWN)),
            "among_PET_with_skeletal_result": distribution(known.pet_skeletal, SKELETAL_KNOWN)}


def pet_by_bone(data):
    scanned = data.loc[data.registry_bone]
    ab = scanned.loc[scanned.abnormal]
    norm = scanned.loc[scanned.normal]
    return {
        "overall": pet_summary(data),
        "among_registry_bone_scans": pet_summary(scanned),
        "abnormal": pet_summary(ab),
        "normal": pet_summary(norm),
        "difference_abnormal_minus_normal": difference(ab.pet, norm.pet),
        "by_bone_class": {key: pet_summary(part)
                          for key, part in partitions(scanned, "bone_class", BONE_RESULTS).items()},
    }


def skeletal_reporting(data, *, risk_levels=RISK):
    bone = data.loc[data.bone_class.eq("SUS")]
    pet = data.loc[data.pet_skeletal.eq("2")]
    return {
        "either_modality": fraction(data.bone_class.eq("SUS") | data.pet_skeletal.eq("2")),
        "both_modalities": fraction(data.bone_class.eq("SUS") & data.pet_skeletal.eq("2")),
        "bone_scan_SUS": fraction(data.bone_class.eq("SUS")),
        "PET_skeletal_class_2": fraction(data.pet_skeletal.eq("2")),
        "among_bone_scan_SUS": pet_summary(bone),
        "among_PET_skeletal_class_2": {
            "bone_scan_performed": fraction(pet.bone),
            "registry_bone_result": fraction(pet.registry_bone),
            "registry_bone_class": distribution(pet.bone_class, tuple(BONE_DEFS)),
            "risk_group": distribution(pet.risk, risk_levels),
        },
    }


def stratum_a_imaging(data, all_bone_scans):
    """Events per 100 men. Each modality contributes at most one documented status per man."""
    result = {
        "bone_scan_performed": fraction(data.bone),
        "registry_bone_scan": fraction(data.registry_bone),
        "registry_abnormal_bone_scan": fraction(data.abnormal),
        "PET_performed": fraction(data.pet),
        "PET_after_abnormal_bone_scan": fraction(data.pet & data.abnormal),
        "PET_equivocal_skeletal_class_1": fraction(data.pet_skeletal.eq("1")),
        "PET_suspicious_skeletal_class_2": fraction(data.pet_skeletal.eq("2")),
        "share_of_all_registry_bone_scans": proportion(data.bone.sum(), all_bone_scans),
    }
    costs_path = ROOT / "scripts" / "params" / "tariffs.csv"
    if not costs_path.exists():
        return result | {"cost_status": "tariffs_file_absent"}
    prices = {}
    with costs_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            modality, unit_cost = row["modality"], float(row["unit_cost_pln"])
            assert modality not in prices, "Duplicate tariff modality"
            assert math.isfinite(unit_cost) and unit_cost >= 0, "Invalid unit tariff"
            prices[modality] = unit_cost
    n_bone, n_pet = result["bone_scan_performed"]["n"], result["PET_performed"]["n"]
    bone_cost, pet_cost = n_bone * prices["bone_scan"], n_pet * prices["PET"]
    return result | {
        "cost_status": "computed",
        "cost_PLN": {
            "bone_scan_unit_cost": prices["bone_scan"], "PET_unit_cost": prices["PET"],
            "bone_scan_count": n_bone, "PET_count": n_pet,
            "bone_scan_total": precise(bone_cost), "PET_total": precise(pet_cost),
            "combined_total": precise(bone_cost + pet_cost),
        },
    }


def course_summary(data):
    persistence = data.loc[data.persistence_assessable & data.persistence.notna(), "persistence"]
    nodes = data.loc[data.pn.isin(("pN0", "pN1")), "pn"].eq("pN1")
    return {
        "men": len(data),
        "diagnostic_PSA_to_surgery_days": median_iqr(data.interval_days),
        "diagnostic_PSA_interval_available": fraction(data.interval_days.notna()),
        "PSA_persistence_assessable": fraction(data.persistence_assessable & data.persistence.notna()),
        "PSA_persistence": fraction(persistence),
        "pathological_node_status": distribution(data.pn, ("pN0", "pN1", "pNX", "missing")),
        "pathological_node_status_assessed": fraction(data.pn.isin(("pN0", "pN1"))),
        "pN1_among_assessed": fraction(nodes),
    }


def clinical_course(data):
    abnormal = data.loc[data.abnormal]
    normal = data.loc[data.normal]
    p_ab = abnormal.loc[abnormal.persistence_assessable & abnormal.persistence.notna(), "persistence"]
    p_n = normal.loc[normal.persistence_assessable & normal.persistence.notna(), "persistence"]
    nodes_ab = abnormal.loc[abnormal.pn.isin(("pN0", "pN1")), "pn"].eq("pN1")
    nodes_n = normal.loc[normal.pn.isin(("pN0", "pN1")), "pn"].eq("pN1")
    return {
        "abnormal": course_summary(abnormal), "normal": course_summary(normal),
        "interval_median_difference_abnormal_minus_normal": median_difference(
            abnormal.interval_days, normal.interval_days
        ),
        "PSA_persistence_difference_abnormal_minus_normal": difference(p_ab, p_n),
        "pN1_among_assessed_difference_abnormal_minus_normal": difference(nodes_ab, nodes_n),
        "interval_input_audit_main_cohort": {
            "PSA_date_day_precision": fraction(data.diagnostic_psa_date_precision.eq("day")),
            "PSA_date_month_precision": fraction(data.diagnostic_psa_date_precision.eq("month")),
            "PSA_date_precision_missing": fraction(data.diagnostic_psa_date_precision.isna()),
            "PSA_date_day_precision_without_usable_date": fraction(
                data.diagnostic_psa_date_precision.eq("day") & data.interval_days.isna()
            ),
            "PSA_persistence_assessable_without_value": fraction(
                data.persistence_assessable & data.persistence.isna()
            ),
        },
    }


def historical_summary(data):
    return {"men": len(data), "documented_bone_scan": fraction(data.release_bone),
            "reviewed_unclassified_without_release_performed": fraction(
                data.safe_result.eq("documented_unclassified") & ~data.release_bone
            ),
            "release_result_all_men": distribution(data.safe_result, SAFE_VALUES),
            "release_result_among_documented_scans": distribution(
                data.loc[data.release_bone, "safe_result"], SAFE_VALUES)}


def historical_description(data):
    sites = partitions(data, "hospital", (*CENTRES, "missing"))
    return {
        "overall": historical_summary(data),
        "by_year": {year: historical_summary(part)
                    for year, part in partitions(data, "year", EARLY_YEARS).items()},
        "by_hospital": {site: historical_summary(part) for site, part in sites.items()},
        "by_hospital_and_year": {
            site: {year: historical_summary(part)
                   for year, part in partitions(group, "year", EARLY_YEARS).items()}
            for site, group in sites.items()
        },
    }


def binary_kappa(table):
    """Unweighted Cohen's kappa with a multinomial delta-method Wald interval."""
    total = int(table.sum())
    if not total or max(table[0, 0], table[1, 1]) == total:
        return {"kappa": None, "ci_low": None, "ci_high": None, "N": total}
    if table.trace() == total:
        return {"kappa": 1.0, "ci_low": None, "ci_high": None, "N": total}
    probabilities = table / total
    rows, columns = probabilities.sum(axis=1), probabilities.sum(axis=0)
    expected = rows @ columns
    kappa = (probabilities.trace() - expected) / (1 - expected)
    # Differentiate chance agreement with respect to each joint probability.
    gradient = (np.eye(2) - (1 - kappa) * (columns[:, None] + rows)) / (1 - expected)
    centred = gradient - (probabilities * gradient).sum()
    margin = Z * math.sqrt((probabilities * centred**2).sum() / total)
    return {"kappa": precise(kappa), "ci_low": precise(max(-1, kappa - margin)),
            "ci_high": precise(min(1, kappa + margin)), "N": total}


def registry_agreement(data):
    paired = data.loc[data.registry_bone & data.safe_result.isin(SAFE_CLASSIFIED)]
    release_abnormal = paired.safe_result.isin(SAFE_ABNORMAL)
    cross_tab = {
        "registry_abnormal_and_release_abnormal": fraction(paired.abnormal & release_abnormal),
        "registry_abnormal_and_release_negative": fraction(paired.abnormal & ~release_abnormal),
        "registry_normal_and_release_abnormal": fraction(~paired.abnormal & release_abnormal),
        "registry_normal_and_release_negative": fraction(~paired.abnormal & ~release_abnormal),
    }
    table = np.array([cell["n"] for cell in cross_tab.values()]).reshape(2, 2)
    return {
        "registry_class_by_release_class": {
            key: distribution(part.safe_result, SAFE_VALUES)
            for key, part in partitions(data, "bone_class", tuple(BONE_DEFS)).items()
        },
        "both_classifiable": fraction(data.registry_bone & data.safe_result.isin(SAFE_CLASSIFIED)),
        "binary_agreement_among_both_classifiable": fraction(paired.abnormal.eq(release_abnormal)),
        "binary_kappa_among_both_classifiable": binary_kappa(table),
        "binary_cross_tab_among_both_classifiable": cross_tab,
        "release_abnormal_without_registry_scan": fraction(
            data.safe_result.isin(SAFE_ABNORMAL) & ~data.registry_bone
        ),
    }


def separation_status(design, outcome):
    """Detect complete and quasi-complete separation in the full design."""
    signed_design = design * (2 * outcome - 1)[:, None]
    terms = signed_design.shape[1]
    complete = linprog(
        np.zeros(terms), A_ub=-signed_design, b_ub=-np.ones(len(outcome)),
        bounds=(None, None), method="highs",
    )
    if complete.success:
        return "complete_separation"
    if complete.status != 2:
        return "separation_diagnostic_failed"
    quasi = linprog(
        -signed_design.mean(axis=0), A_ub=-signed_design, b_ub=np.zeros(len(outcome)),
        bounds=(-1, 1), method="highs",
    )
    if not quasi.success:
        return "separation_diagnostic_failed"
    return "quasi_complete_separation" if -quasi.fun > 1e-8 else None


def abnormal_model(data):
    # Missing stratum and missing covariate values are omitted from model fitting.
    known_risk = data.loc[data.stratum.isin(("A", "B"))]
    model_data = known_risk.loc[
        known_risk.hospital.isin(CENTRES) & known_risk.year.isin(YEARS)
        & np.isfinite(known_risk.age.astype(float))
    ]
    y = model_data.abnormal.to_numpy(dtype=int)
    terms = {
        "intercept": np.ones(len(y)),
        "stratum_A_vs_B": model_data.stratum.eq("A").to_numpy(dtype=int),
        "private_hospital_vs_public_hospital": model_data.hospital.eq("private_hospital").to_numpy(dtype=int),
        "year_2025_vs_2024": model_data.year.eq("2025").to_numpy(dtype=int),
        "year_2026_vs_2024": model_data.year.eq("2026").to_numpy(dtype=int),
        "age_per_5_years": model_data.age.to_numpy(dtype=float) / 5,
    }
    covariate_groups = {"stratum": ("A", "B"), "hospital": CENTRES, "year": YEARS}
    margins = {
        col: {key: fraction(part.abnormal)
              for key, part in partitions(model_data, col, levels).items()}
        for col, levels in covariate_groups.items()
    }
    events, total = int(y.sum()), len(y)
    sparse = [
        f"{column}.{level}" for column, levels in margins.items() for level, cell in levels.items()
        if min(cell["n"], cell["N"] - cell["n"]) < 5
    ]
    result = {
        "N": total, "events": events, "event_fraction": proportion(events, total),
        "eligible_before_missing_risk": len(data),
        "omitted_missing_risk": len(data) - len(known_risk),
        "omitted_other_covariates": len(known_risk) - total,
        "outcome_by_covariate_level": margins, "sparse_covariate_levels": sparse, "estimates": {},
    }
    design = np.column_stack(list(terms.values()))
    if not total:
        return result | {"status": "no_complete_observations"}
    if np.linalg.matrix_rank(design) < design.shape[1]:
        return result | {"status": "rank_deficient"}
    separation = separation_status(design, y)
    if separation is not None:
        return result | {"status": separation}
    if sparse or min(events, total - events) < 5:
        return result | {"status": "sparse_cells"}
    with warnings.catch_warnings():
        for warning_type in (ConvergenceWarning, HessianInversionWarning,
                             PerfectSeparationWarning, RuntimeWarning):
            warnings.simplefilter("error", warning_type)
        try:
            model = Logit(y, design, check_rank=False).fit(method="newton", maxiter=100, disp=False)
        except (PerfectSeparationError, PerfectSeparationWarning):
            return result | {"status": "separation_during_fit"}
        except (np.linalg.LinAlgError, ConvergenceWarning, HessianInversionWarning, RuntimeWarning):
            return result | {"status": "fit_failed"}
    if not model.mle_retvals["converged"]:
        return result | {"status": "nonconvergent"}
    limits = model.conf_int(alpha=0.05)
    if not (np.isfinite(limits).all() and np.isfinite(model.params).all()):
        return result | {"status": "nonfinite_model_intervals"}
    estimates = {
        name: {"odds_ratio": precise(math.exp(beta)), "ci_low": precise(math.exp(low)),
               "ci_high": precise(math.exp(high)), "N": total, "events": events}
        for name, beta, (low, high) in zip(terms, model.params, limits, strict=True)
        if name != "intercept"
    }
    return result | {"status": "estimated", "estimates": estimates}


def sensitivity_results(data):
    a = data.loc[data.stratum.eq("A")]
    # A PET in any record counts unless the database labels it postoperative; a counted registry PET stays counted.
    postoperative = data.pet_timing_database.eq("postoperative").fillna(False) & ~data.pet
    eligible_release_pet = data.release_pet & ~postoperative
    any_record = data.assign(
        bone=data.release_bone, pet=eligible_release_pet,
        pet_skeletal=data.mapped_pet_skeletal.where(eligible_release_pet, "no_registry_entry"),
    )
    c_a = any_record.loc[any_record.stratum.eq("A")]
    c_b = any_record.loc[any_record.stratum.eq("B")]
    narrow = a.assign(abnormal=a.bone_class.isin(("EQV", "SUS")), normal=a.normal | a.bone_class.eq("FOC"))
    reviewed_abnormal = a.safe_result.isin(SAFE_ABNORMAL)
    expanded = a.assign(
        abnormal=a.abnormal | (a.registry_bone & reviewed_abnormal),
        normal=a.normal & ~reviewed_abnormal,
    )
    versions = {
        "a_strict_low_risk": data.loc[data.strict_low],
        "b_robot_assisted_only": a.loc[a.robotic],
        "c_examinations_documented_in_any_record": c_a,
        "d_abnormal_without_FOC": narrow,
        "e_abnormal_registry_or_reviewed": expanded,
        "g_without_cT2c": a.loc[a.clinical_t.ne("cT2c")],
        "h_robot_assisted_public_hospital": a.loc[a.robotic & a.hospital.eq("public_hospital")],
        "i_private_hospital": a.loc[a.hospital.eq("private_hospital")],
    }
    results = {}
    for name, part in versions.items():
        results[name] = {
            "imaging": imaging_description(part),
            "bone_scan": scan_description(part),
            "pet_with_bone_scan": pet_by_bone(part),
        }
    results["d_abnormal_without_FOC"]["definition_audit"] = {
        "FOC_counted_with_normal_scans": fraction(a.bone_class.eq("FOC")),
    }
    results["e_abnormal_registry_or_reviewed"]["definition_audit"] = {
        "reclassified_registry_normal": fraction(a.normal & reviewed_abnormal),
        "reviewed_abnormal_outside_registry_scan_denominator": fraction(~a.registry_bone & reviewed_abnormal),
    }
    c = results["c_examinations_documented_in_any_record"]
    c["definition_audit"] = {
        "postoperative_PET_excluded_among_all_PET_in_any_record": fraction(postoperative.loc[a.index[a.release_pet]]),
    }
    b_imaging = imaging_patterns(c_b)
    c["risk_group_difference_A_minus_B"] = {
        "bone_scan_performed": difference(c_a.bone, c_b.bone),
        "group_B_imaging": {key: b_imaging[key] for key in ("men", "bone_scan_performed", "PET_performed", "pattern")},
    }
    return results


def compare_groups(a, b):
    scanned_a, scanned_b = a.loc[a.bone], b.loc[b.bone]
    return {
        "bone_scan_performed": difference(a.bone, b.bone),
        "abnormal_among_bone_scans": difference(scanned_a.abnormal, scanned_b.abnormal),
        "PET_performed": difference(a.pet, b.pet),
        "PET_after_abnormal_bone_scan": difference(a.loc[a.abnormal].pet, b.loc[b.abnormal].pet),
    }


def high_risk_criterion(data):
    return data.grade.isin(("4", "5")) | (data.highest_psa.gt(20) & np.isfinite(data.highest_psa))


def rebuild_risk(data):
    """Apply the specified EAU groups with the higher-risk criteria first."""
    psa = data.highest_psa
    grade = data.grade
    localised = data.clinical_t.isin(CLINICAL_T_LOCALISED)
    advanced = data.clinical_t.isin(CLINICAL_T_ADVANCED) | data.clinical_n.eq("cn1")
    psa_below_10 = psa.ge(0) & psa.lt(10)
    psa_10_to_20 = psa.between(10, 20, inclusive="both")
    return pd.Series(
        np.select(
            [
                advanced, localised & high_risk_criterion(data),
                localised & (grade.eq("3") | (grade.eq("2") & psa_10_to_20)),
                localised & ((grade.eq("2") & psa_below_10) | (grade.eq("1") & psa_10_to_20)),
                localised & grade.eq("1") & psa_below_10,
            ],
            ("locally_advanced", "high", "unfavourable_intermediate", "favourable_intermediate", "low"),
            default="not_classifiable",
        ), index=data.index,
    )


def risk_audit(data, checks):
    rebuilt = rebuild_risk(data)
    stored = data.stored_risk
    mismatch = stored.ne(rebuilt)
    check(checks, "rebuilt_risk_matches_stored", int((~mismatch).sum()), 514)
    criteria = data.higher_stage_missing_criterion.value_counts()
    return {
        "cross_tab_stored_by_rebuilt": {
            key: distribution(rebuilt.loc[part.index], STORED_RISK)
            for key, part in partitions(data, "stored_risk", STORED_RISK).items()
        },
        "differ": fraction(mismatch),
        "differ_both_classifiable": fraction(mismatch.loc[
            stored.ne("not_classifiable") & rebuilt.ne("not_classifiable")
        ]),
        "stored_only_classifiable": fraction(
            stored.ne("not_classifiable") & rebuilt.eq("not_classifiable")
        ),
        "rebuilt_only_classifiable": fraction(
            stored.eq("not_classifiable") & rebuilt.ne("not_classifiable")
        ),
        "clinical_N1": fraction(data.clinical_n.eq("cn1")),
        "clinical_N_documented": fraction(data.clinical_n.isin(("cn0", "cn1"))),
        "PSA_exactly_10_ng_mL": fraction(data.highest_psa.eq(10)),
        "PSA_exactly_20_ng_mL": fraction(data.highest_psa.eq(20)),
        "higher_stage_missing_by_criterion": {key: int(criteria.get(key, 0)) for key in HIGHER_RISK_CRITERIA},
    }


def rule_counts(data):
    return {
        "bone_scan_registry": distribution(data.bone_class, tuple(BONE_DEFS)),
        "PET_registry": distribution(data.pet_class, tuple(PET_REPORT_DEFS)),
        "PET_skeletal": distribution(data.mapped_pet_skeletal, tuple(SKELETAL_DEFS)),
        "primary_PET_report": distribution(data.loc[data.pet, "pet_class"], PET_ENTRIES),
        "primary_PET_skeletal": distribution(data.loc[data.pet, "pet_skeletal"], (*SKELETAL_KNOWN, "NA")),
    }


def verify_anchors(data, results, checks):
    a = results["imaging"]["by_stratum"]["A"]
    scan = results["bone_scan"]
    pet = results["pet_with_bone_scan"]["A"]
    release = data.assign(bone=data.release_bone, pet=data.release_pet)
    overall_release_pattern = imaging_patterns(release)["pattern"]
    release_pet_abnormal = fraction(release.loc[release.abnormal, "pet"])
    release_pet_normal = fraction(release.loc[release.normal, "pet"])
    strict = results["sensitivity"]["a_strict_low_risk"]
    strict_imaging = strict["imaging"]
    strict_scan = strict["bone_scan"]["overall"]
    strict_pet = strict["pet_with_bone_scan"]
    anchors_c = results["sensitivity"]["c_examinations_documented_in_any_record"]
    c_comparison = anchors_c["risk_group_difference_A_minus_B"]
    c_b = c_comparison["group_B_imaging"]
    b_postoperative_pet = results["imaging"]["PET_timing_audit"]["B"]["postoperative_among_release_PET"]
    anchors = {
        "anchor_registry_bone_scans": (scan["overall"]["registry_recorded"]["n"], 456),
        "anchor_registry_abnormal": (scan["overall"]["abnormal"]["n"], 82),
        "anchor_stratum_A_men": (a["men"], 292),
        "anchor_stratum_A_registry_bone_scans": (scan["by_stratum"]["A"]["registry_recorded"]["n"], 269),
        "anchor_stratum_A_registry_abnormal": (scan["by_stratum"]["A"]["abnormal"]["n"], 47),
        "anchor_release_PET_among_abnormal": ([release_pet_abnormal[k] for k in ("n", "N")], [64, 82]),
        "anchor_release_PET_among_normal": ([release_pet_normal[k] for k in ("n", "N")], [68, 374]),
        "anchor_release_imaging_patterns": (
            {key: overall_release_pattern[key]["n"] for key in PATTERNS},
            dict(zip(PATTERNS, (325, 144, 43, 2), strict=True)),
        ),
        "anchor_A_primary_PET": ([a["PET_performed"][k] for k in ("n", "N")], [68, 292]),
        "anchor_A_primary_PET_among_abnormal": (
            [pet["abnormal"]["PET_performed"][k] for k in ("n", "N")], [34, 47],
        ),
        "anchor_A_primary_PET_among_normal": (
            [pet["normal"]["PET_performed"][k] for k in ("n", "N")], [14, 222],
        ),
        "anchor_A_primary_PET_difference_pp": (round(pet["difference_abnormal_minus_normal"]["difference_pp"], 1), 66.0),
        "anchor_A_skeletal_results_after_abnormal_scan": (
            [pet["abnormal"]["skeletal_result"][k]["n"] for k in (*SKELETAL_KNOWN, "NA")],
            [29, 4, 1, 0],
        ),
        "anchor_strict_low_risk_men": (strict_imaging["overall"]["men"], 105),
        "anchor_strict_low_risk_men_classified_low": (
            strict_imaging["by_risk"].get("low", {}).get("men", 0), 105,
        ),
        "anchor_strict_low_risk_scans": (
            [strict_scan[key]["n"] for key in ("registry_recorded", "abnormal", "normal")], [102, 19, 83],
        ),
        "anchor_strict_low_risk_PET_among_abnormal": (
            [strict_pet["abnormal"]["PET_performed"][k] for k in ("n", "N")], [14, 19],
        ),
        "anchor_strict_low_risk_PET_among_normal": (
            [strict_pet["normal"]["PET_performed"][k] for k in ("n", "N")], [1, 83],
        ),
        "anchor_c_bone_scans": (
            [anchors_c["imaging"]["overall"]["bone_scan_performed"][k] for k in ("n", "N")], [272, 292],
        ),
        "anchor_c_PET": (
            [anchors_c["imaging"]["overall"]["PET_performed"][k] for k in ("n", "N")], [71, 292],
        ),
        "anchor_c_PET_among_abnormal": (
            [anchors_c["pet_with_bone_scan"]["abnormal"]["PET_performed"][k] for k in ("n", "N")], [34, 47],
        ),
        "anchor_c_PET_among_normal": (
            [anchors_c["pet_with_bone_scan"]["normal"]["PET_performed"][k] for k in ("n", "N")], [17, 222],
        ),
        "anchor_c_postoperative_PET_excluded": (
            [anchors_c["definition_audit"]["postoperative_PET_excluded_among_all_PET_in_any_record"][k]
             for k in ("n", "N")], [7, 78],
        ),
        "anchor_c_bone_scan_difference_A_minus_B": (
            c_comparison["bone_scan_performed"],
            {"n_1": 272, "N_1": 292, "n_0": 173, "N_0": 196, "difference_pp": 4.885379,
             "ci_low": -0.266106, "ci_high": 10.653515},
        ),
        "anchor_c_B_imaging": (
            {"men": c_b["men"], "bone_scan": c_b["bone_scan_performed"]["n"],
             "PET": c_b["PET_performed"]["n"], **{key: c_b["pattern"][key]["n"] for key in PATTERNS}},
            {"men": 196, "bone_scan": 173, "PET": 98, "bone_scan_only": 98, "bone_scan_and_pet": 75,
             "pet_only": 23, "neither": 0},
        ),
        "anchor_B_release_PET_labelled_postoperative": (
            [b_postoperative_pet[k] for k in ("n", "N")], [8, 104],
        ),
        "anchor_higher_stage_missing_by_criterion": (
            results["eau_risk_check"]["higher_stage_missing_by_criterion"],
            dict(zip(HIGHER_RISK_CRITERIA, (10, 6, 3), strict=True)),
        ),
    }
    for name, (observed, expected) in anchors.items():
        check(checks, name, observed, expected)
    groups = reference_groups(data)
    for group, expected in (
        ("overall", [7.11, 5.10, 11.20]),
        ("A", [6.17, 4.58, 8.89]),
        ("B", [10.45, 6.19, 17.10]),
        ("not_classifiable", [7.60, 5.80, 9.91]),
    ):
        psa = results["cohort"]["descriptive"][group]["PSA_ng_mL"]
        observed = [half_up(psa[key], 2) for key in ("median", "q1", "q3")]
        check(checks, f"anchor_{group}_highest_PSA_median_q1_q3", observed, expected)
    for group, level, expected_imaging, expected_findings in (
        ("higher_stage_missing", "by_risk", (19, 14, 9, 4, 5, 0), (1, 13, 11, 2, 1, 0, 0)),
        ("not_classifiable", "by_risk", (26, 24, 5, 3, 2, 0), (3, 21, 20, 1, 2, 0, 1)),
        ("B", "by_stratum", (196, 163, 83, 50, 33, 0), (32, 131)),
    ):
        imaging = results["imaging"][level][group]
        measures = {
            "men": imaging["men"], "bone_scan": imaging["bone_scan_performed"]["n"],
            "PET": imaging["PET_performed"]["n"],
            **{key: imaging["pattern"][key]["n"] for key in PATTERNS[1:]},
        }
        check(checks, f"anchor_{group}_imaging", measures, dict(zip(measures, expected_imaging, strict=True)))
        record = scan[level][group]
        findings = {key: record[key]["n"] for key in ("abnormal", "normal")}
        if level == "by_risk":
            findings.update({key: record["class"][key]["n"] for key in BONE_RESULTS})
        check(checks, f"anchor_{group}_scan_findings", findings,
              dict(zip(findings, expected_findings, strict=True)))
    for key, expected in (
        ("g_without_cT2c", [266, 248, 43]),
        ("h_robot_assisted_public_hospital", [177, 162, 28]),
        ("i_private_hospital", [108, 101, 18]),
    ):
        record = results["sensitivity"][key]
        observed = [record["imaging"]["overall"]["men"], record["bone_scan"]["overall"]["registry_recorded"]["n"],
                    record["bone_scan"]["overall"]["abnormal"]["n"]]
        check(checks, f"anchor_{key}_men_scanned_abnormal", observed, expected)
    check(checks, "registry_scans_without_release_scan", int((data.registry_bone & ~data.release_bone).sum()), 0,
          required=False)
    check(checks, "registry_PET_entries_without_release_PET", int((data.registry_pet & ~data.release_pet).sum()), 0,
          required=False)
    check(checks, "primary_PET_with_postoperative_timing", int((data.pet & data.pet_timing.eq("postoperative")).sum()), 0)
    check(checks, "primary_PET_without_skeletal_category",
          int((data.pet & ~data.pet_skeletal.isin((*SKELETAL_KNOWN, "NA"))).sum()), 0)
    check(checks, "negative_diagnostic_PSA_intervals",
          int(data.interval_days.lt(0).sum()), 0, required=False)


def analyze(data, earlier, usa, checks):
    registry_scans = data.loc[data.registry_bone]
    groups = reference_groups(data)
    findings = scan_description(data, main=True)
    findings["adjusted_model"] = abnormal_model(registry_scans)
    imaging = imaging_description(data, main=True)
    imaging["risk_group_differences_A_minus_B"] = compare_groups(groups["A"], groups["B"])
    imaging["PET_timing_audit"] = {
        key: {
            "postoperative_among_release_PET": fraction(part.loc[part.release_pet].pet_timing_database.eq("postoperative")),
            "postoperative_among_registry_PET": fraction(part.loc[part.registry_pet].pet_timing_database.eq("postoperative")),
        }
        for key, part in groups.items()
    }
    a = groups["A"]
    results = {
        "cohort": {
            "period_start_month": str(MAIN_START),
            "period_end_month": str(MAIN_END),
            "descriptive": {key: cohort_description(part) for key, part in groups.items()},
            "stratum_share": distribution(data.stratum, STRATA),
            "risk_group_share": distribution(data.risk, RISK),
            "US_arm_scan_status_unassessed": proportion(*usa),
        },
        "imaging": imaging,
        "bone_scan": findings,
        "pet_with_bone_scan": {key: pet_by_bone(part) for key, part in groups.items()},
        "skeletal_metastasis": {
            "overall": skeletal_reporting(data),
            "by_risk": {key: skeletal_reporting(part)
                        for key, part in partitions(data, "risk", RISK).items()},
            "by_stratum": {key: skeletal_reporting(groups[key], risk_levels=STORED_RISK if key == "A" else RISK)
                           for key in STRATA},
        },
        "stratum_A_per_100": stratum_a_imaging(a, data.bone.sum()),
        "course": clinical_course(data) | {
            "by_stratum": {key: clinical_course(groups[key]) for key in STRATA},
        },
        "earlier_period": historical_description(earlier),
        "sensitivity": sensitivity_results(data),
        "class_counts": rule_counts(data) | {
            "by_stratum": {key: rule_counts(groups[key]) for key in STRATA},
            "bone_registry_and_reviewed": {key: registry_agreement(part) for key, part in groups.items()},
        },
        "checks": checks,
        "eau_risk_check": risk_audit(data, checks),
    }
    verify_anchors(data, results, checks)
    return results


RESULT_FIELDS = (
    ("proportion", {"n", "N", "pct", "ci_low", "ci_high"}),
    ("difference_in_proportions", {"n_1", "N_1", "n_0", "N_0", "difference_pp"}),
    ("median", {"N", "median", "q1", "q3"}),
    ("difference_in_medians", {"N_1", "N_0", "difference_days"}),
    ("odds_ratio", {"odds_ratio", "N", "events"}),
    ("check", {"status", "observed", "expected"}),
)


def result_rows(tree, path):
    if not isinstance(tree, dict):
        yield {"key": path, "type": "value", "value": tree}
        return
    for name, fields in RESULT_FIELDS:
        if fields <= tree.keys():
            yield {"key": path, "type": name} | tree
            return
    for key, value in tree.items():
        yield from result_rows(value, f"{path}.{key}")


CSV_COLUMNS = (
    "key", "type", "n", "N", "pct", "ci_low", "ci_high", "n_1", "N_1", "n_0", "N_0", "difference_pp",
    "median", "q1", "q3", "cohort_N", "missing", "difference_days", "resamples", "seed", "odds_ratio",
    "events", "status", "observed", "expected", "value",
)


def cell(value):
    if isinstance(value, (list, dict)):
        return json.dumps(value, ensure_ascii=False, sort_keys=True)
    return value


def write_csv(path, fieldnames, rows):
    target = NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=path.parent, delete=False)
    temporary = Path(target.name)
    try:
        with target:
            writer = csv.DictWriter(target, fieldnames=fieldnames, lineterminator="\n")
            writer.writeheader()
            writer.writerows({key: cell(value) for key, value in row.items()} for row in rows)
        temporary.chmod(0o644)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def write_text(path, content):
    target = NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False)
    temporary = Path(target.name)
    try:
        with target:
            target.write(content)
        temporary.chmod(0o644)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def write_json(path, obj):
    write_text(path, json.dumps(obj, ensure_ascii=False, allow_nan=False, indent=2) + "\n")


COHORT_HEADERS = {
    "overall": "All men",
    "A": "Low or favourable intermediate risk",
    "B": "Higher risk",
    "not_classifiable": "Risk not classifiable",
}
RISK_LABELS = {
    "low": "Low", "favourable_intermediate": "Favourable intermediate",
    "unfavourable_intermediate": "Unfavourable intermediate", "high": "High",
    "locally_advanced": "Locally advanced", "higher_stage_missing": "Higher risk, stage not recorded",
    "not_classifiable": "Risk not classifiable",
}
PATTERN_LABELS = dict(zip(
    PATTERNS, ("Bone scan only", "Bone scan and PET", "PET only", "Neither"), strict=True
))
GROUP_SUFFIXES = {"overall": "overall", **{key: f"by_stratum.{key}" for key in STRATA}}
FINDING_LABELS = {**{key: BONE_DEFS[key] for key in BONE_RESULTS}, "normal": "Normal", "abnormal": "Abnormal"}
PET_SKELETAL_LABELS = {key: SKELETAL_DEFS[key] for key in (*SKELETAL_KNOWN, "NA")}
IMAGING_LABELS = {
    "men": "Men",
    "bone_scan_performed": "Bone scan performed",
    "PET_performed": "PET performed",
    "any_skeletal_imaging": "Any skeletal imaging",
    "PET_among_men_without_bone_scan": "PET among men without a bone scan",
    **{f"pattern.{key}": label for key, label in PATTERN_LABELS.items()},
}
DIFFERENCE_LABELS = {
    "bone_scan_performed": "Bone scan performed",
    "abnormal_among_bone_scans": "Abnormal finding among men with a bone scan",
    "PET_performed": "PET performed",
    "PET_after_abnormal_bone_scan": "PET among men with an abnormal bone scan",
}
SENSITIVITY_LABELS = {
    "a_strict_low_risk": "a. Strict low risk",
    "b_robot_assisted_only": "b. Robot-assisted operations",
    "c_examinations_documented_in_any_record": "c. Examinations documented in any record",
    "d_abnormal_without_FOC": "d. Abnormal findings excluding focal uptake without a conclusion",
    "e_abnormal_registry_or_reviewed": "e. Abnormal finding in the operative entry or reviewed report",
    "g_without_cT2c": "g. Excluding clinical stage cT2c",
    "h_robot_assisted_public_hospital": "h. Robot-assisted operations at the public hospital",
    "i_private_hospital": "i. Operations at the private hospital",
}
MODEL_LABELS = {
    "age_per_5_years": "Age, per 5 years",
    "stratum_A_vs_B": "Low or favourable intermediate risk vs higher risk",
    "private_hospital_vs_public_hospital": "Private hospital vs public hospital",
    "year_2025_vs_2024": "2025 vs 2024",
    "year_2026_vs_2024": "2026 vs 2024",
}
CHARACTERISTIC_LABELS = {
    "men": "Men", "age_years": "Age, years", "PSA_ng_mL": "Highest preoperative PSA, ng/mL",
    "biopsy_grade_group": "Biopsy Grade Group", "clinical_T": "Clinical T",
    "hospital": "Hospital", "platform": "Surgical platform", "surgery_year": "Surgery year",
}
COURSE_LABELS = {
    "men": "Men",
    "diagnostic_PSA_to_surgery_days": "Diagnostic PSA to surgery, days",
    "diagnostic_PSA_interval_available": "Diagnostic PSA interval available",
    "PSA_persistence_assessable": "PSA persistence assessable",
    "PSA_persistence": "PSA persistence among assessable men",
    "pathological_node_status_assessed": "Pathological node status assessed",
    "pN1_among_assessed": "pN1 among men with nodes assessed",
    "pathological_node_status.pN0": "pN0",
    "pathological_node_status.pN1": "pN1",
    "pathological_node_status.pNX": "pNX",
    "pathological_node_status.missing": "Pathological node status missing",
}
COURSE_DIFFERENCE_LABELS = {
    "interval_median_difference_abnormal_minus_normal": "Median diagnostic PSA-to-surgery interval, days",
    "PSA_persistence_difference_abnormal_minus_normal": "PSA persistence, percentage points",
    "pN1_among_assessed_difference_abnormal_minus_normal": "pN1 among men with nodes assessed, percentage points",
}
PER_100_LABELS = {
    "registry_bone_scan": "Bone scan",
    "registry_abnormal_bone_scan": "Abnormal bone scan",
    "PET_performed": "PET",
    "PET_after_abnormal_bone_scan": "PET with an abnormal bone scan",
    "PET_equivocal_skeletal_class_1": PET_SKELETAL_LABELS["1"],
    "PET_suspicious_skeletal_class_2": PET_SKELETAL_LABELS["2"],
    "share_of_all_registry_bone_scans": "Share of all bone scans performed in this group",
}


def percent(result):
    n, total = result["n"], result["N"]
    return f'{n}/{total} ({result["pct"]:.1f}%)' if total else f"{n}/{total}"


def confidence_limits(result, digits=1):
    if result["ci_low"] is None:
        return ""
    return f'{result["ci_low"]:.{digits}f} to {result["ci_high"]:.{digits}f}'


def point_and_limits(label, result):
    return {label: percent(result), f"{label} 95% CI (%)": confidence_limits(result)}


def med_iqr(result, digits=None):
    if not result["N"]:
        return ""
    if result["median"] is None:
        return f"not shown (fewer than {MIN_MEN_FOR_QUANTILES} men)"
    if digits is None:
        shown = [format(result[key], "g") for key in ("median", "q1", "q3")]
    else:
        shown = [f"{half_up(result[key], digits):.{digits}f}" for key in ("median", "q1", "q3")]
    return f"{shown[0]} ({shown[1]}–{shown[2]})"


def difference_text(result):
    value = result.get("difference_pp", result.get("difference_days"))
    return f"{value:.1f}" if value is not None else ""


def get_result(tree, path):
    for key in path.split("."):
        tree = tree[key]
    return tree


def with_missing_if_present(levels):
    return [level for level, result in levels.items() if level != "missing" or result["n"]]


def characteristic_rows(data):
    for key, label in CHARACTERISTIC_LABELS.items():
        if key in ("men", "age_years", "PSA_ng_mL"):
            yield key, label, ""
            missing = {"age_years": "age_missing", "PSA_ng_mL": "PSA_missing"}.get(key)
            if missing and data[missing]["n"]:
                yield missing, label, "Missing"
            continue
        for level, result in data[key].items():
            if not result["n"]:
                continue
            name = HOSPITAL_LABELS.get(level, "Missing" if level == "missing" else level)
            yield f"{key}.{level}", label, name


def table_one(directory, results):
    data = results["cohort"]["descriptive"]
    rows = []
    for path, label, category in characteristic_rows(data["overall"]):
        values = {}
        for group, header in COHORT_HEADERS.items():
            result = get_result(data[group], path)
            if path in ("age_years", "PSA_ng_mL"):
                values[header] = med_iqr(result, 0 if path == "age_years" else 1)
            else:
                values[header] = percent(result) if isinstance(result, dict) else result
        rows.append({"Characteristic": label, "Category": category, **values})
    write_csv(directory / "Table_1.csv", tuple(rows[0]), rows)


def table_two(directory, results):
    imaging = results["imaging"]
    groups = [("Overall", "All men", imaging["overall"])]
    groups += [("Risk group", RISK_LABELS[key], imaging["by_risk"][key]) for key in RISK]
    groups += [("Combined risk group", COHORT_HEADERS[key], imaging["by_stratum"][key]) for key in STRATA]
    rows = []
    for grouping, label, data in groups:
        row = {"Grouping": grouping, "Group": label, "Men": data["men"]}
        for key, measure in IMAGING_LABELS.items():
            if key != "men":
                row.update(point_and_limits(measure, get_result(data, key)))
        rows.append(row)
    write_csv(directory / "Table_2.csv", tuple(rows[0]), rows)


def table_three(directory, results):
    rows = []
    for level, label in FINDING_LABELS.items():
        row = {"Bone-scan finding": label}
        for group in ("A", "B"):
            group_name = COHORT_HEADERS[group]
            scan = results["bone_scan"]["by_stratum"][group]
            pet = results["pet_with_bone_scan"][group]
            finding = scan["class"][level] if level in BONE_RESULTS else scan[level]
            subset = pet["by_bone_class"][level] if level in BONE_RESULTS else pet[level]
            row.update(point_and_limits(f"{group_name} | Share of bone scans", finding))
            row.update(point_and_limits(f"{group_name} | PET performed", subset["PET_performed"]))
            for key, name in PET_SKELETAL_LABELS.items():
                row.update(point_and_limits(f"{group_name} | {name}", subset["skeletal_result"][key]))
        rows.append(row)
    write_csv(directory / "Table_3.csv", tuple(rows[0]), rows)


def table_rule_counts(directory, results):
    counts = results["class_counts"]
    groups = {"overall": counts, **counts["by_stratum"]}
    rows = []
    bone_rules = {
        "NEG": "Negative for skeletal metastasis without a benign or nonspecific focus",
        "BEN": "Negative conclusion with a benign, stable or nonspecific focus",
        "EQV": "Uncertain cause or a recommendation for verification",
        "FOC": "Focal uptake described without an interpretation",
        "SUS": "Skeletal metastasis reported, considered possible or suspected",
    }
    for measure, heading, labels, rules in (
        ("bone_scan_registry", "Bone-scan entry among all men", BONE_DEFS, bone_rules),
        ("PET_registry", "PET entry before timing exclusions, among all men", PET_REPORT_DEFS, {}),
        ("primary_PET_skeletal", "PET skeletal result among men with PET", PET_SKELETAL_LABELS, {}),
    ):
        for key, label in labels.items():
            row = {"Examination and denominator": heading, "Finding or status": label,
                   "Bone-scan assignment rule": rules.get(key, "")}
            for group, group_name in COHORT_HEADERS.items():
                row.update(point_and_limits(group_name, groups[group][measure][key]))
            rows.append(row)
    write_csv(directory / "Table_S1.csv", tuple(rows[0]), rows)


def table_sensitivity(directory, results):
    rows = []
    for key, label in SENSITIVITY_LABELS.items():
        sensitivity = results["sensitivity"][key]
        imaging, scan, pet = (sensitivity[name] for name in ("imaging", "bone_scan", "pet_with_bone_scan"))
        difference_result = pet["difference_abnormal_minus_normal"]
        rows.append({
            "Sensitivity analysis": label, "Men": imaging["overall"]["men"],
            **point_and_limits("Bone scan performed", imaging["overall"]["bone_scan_performed"]),
            **point_and_limits("Abnormal finding among men with a bone scan result", scan["overall"]["abnormal"]),
            **point_and_limits("PET with abnormal bone scan", pet["abnormal"]["PET_performed"]),
            **point_and_limits("PET with normal bone scan", pet["normal"]["PET_performed"]),
            "Difference in PET use, percentage points": difference_text(difference_result),
            "Difference 95% CI, percentage points": confidence_limits(difference_result),
        })
    write_csv(directory / "Table_S2.csv", tuple(rows[0]), rows)


def table_model(directory, model):
    fields = ("Predictor", "Odds ratio", "95% CI", "Men with abnormal finding", "Model status")
    status = model["status"].replace("_", " ").capitalize()
    sample = percent(model["event_fraction"])
    rows = [{
        "Predictor": MODEL_LABELS[key], "Odds ratio": f'{value["odds_ratio"]:.2f}',
        "95% CI": confidence_limits(value, 2), "Men with abnormal finding": sample, "Model status": status,
    } for key, value in model["estimates"].items()]
    if not rows:
        rows.append({"Men with abnormal finding": sample, "Model status": status})
    write_csv(directory / "Table_S3.csv", fields, rows)


def course_groups(results):
    overall = results["course"]
    return {"overall": overall, **overall["by_stratum"]}


def course_keys(overall):
    return {
        key: label for key, label in COURSE_LABELS.items()
        if not key.endswith(".missing") or any(get_result(overall[group], key)["n"]
                                              for group in ("abnormal", "normal"))
    }


def table_course(directory, results):
    groups = course_groups(results)
    rows = []
    for group, label in COHORT_HEADERS.items():
        data = groups[group]
        for key, measure in course_keys(groups["overall"]).items():
            row = {"Risk group": label, "Measure": measure}
            for subset, name in (("abnormal", "Abnormal"), ("normal", "Normal")):
                value = get_result(data[subset], key)
                if key == "men":
                    row[name] = value
                elif key == "diagnostic_PSA_to_surgery_days":
                    row[name] = med_iqr(value)
                else:
                    row.update(point_and_limits(name, value))
            rows.append(row)
        for key, measure in COURSE_DIFFERENCE_LABELS.items():
            value = data[key]
            rows.append({"Risk group": label, "Measure": measure,
                         "Abnormal minus normal": difference_text(value),
                         "Difference 95% CI": confidence_limits(value)})
    fields = ("Risk group", "Measure", "Abnormal", "Abnormal 95% CI (%)", "Normal", "Normal 95% CI (%)",
              "Abnormal minus normal", "Difference 95% CI")
    write_csv(directory / "Table_S4.csv", fields, rows)


def historical_periods(data):
    yield "All hospitals", "All years", "overall", data["overall"]
    for year, part in data["by_year"].items():
        yield "All hospitals", year, f"by_year.{year}", part
    for key, part in data["by_hospital"].items():
        if part["men"]:
            yield HOSPITAL_LABELS.get(key, "Hospital missing"), "All years", f"by_hospital.{key}", part
    for key, years in data["by_hospital_and_year"].items():
        for year, part in years.items():
            if part["men"]:
                yield HOSPITAL_LABELS.get(key, "Hospital missing"), year, f"by_hospital_and_year.{key}.{year}", part


def table_historical(directory, data):
    groups = tuple(historical_periods(data))
    rows = []
    reviewed_labels = {
        key: label for key, label in SAFE_DEFS.items()
        if key != "missing" or data["overall"]["release_result_all_men"][key]["n"]
    }
    for site, year, _, group in groups:
        for result_key, denominator in (
            ("release_result_all_men", "All men"),
            ("release_result_among_documented_scans", "Men with documented bone scan"),
        ):
            row = {"Hospital": site, "Year": year, "Men": group["men"],
                   **point_and_limits("Documented bone scan", group["documented_bone_scan"]),
                   "Denominator for bone-scan findings": denominator}
            for key, description in reviewed_labels.items():
                row.update(point_and_limits(description, group[result_key][key]))
            rows.append(row)
    write_csv(directory / "Table_S5.csv", tuple(rows[0]), rows)


def table_agreement(directory, results):
    agreement = results["class_counts"]["bone_registry_and_reviewed"]
    missing_review = any(values["missing"]["n"]
                         for values in agreement["overall"]["registry_class_by_release_class"].values())
    rows = []
    for key, label in COHORT_HEADERS.items():
        for level, reviewed in agreement[key]["registry_class_by_release_class"].items():
            row = {"Risk group": label, "Bone-scan entry": BONE_DEFS[level]}
            for category, result in reviewed.items():
                if category != "missing" or missing_review:
                    row.update(point_and_limits(SAFE_DEFS[category], result))
            rows.append(row)
    write_csv(directory / "Table_S6.csv", tuple(rows[0]), rows)


def risk_cross_tab(data):
    cross_tab = data["cross_tab_stored_by_rebuilt"]
    return [{
        "Stored EAU risk group": RISK_LABELS[stored],
        **{RISK_LABELS[rebuilt]: count["n"] for rebuilt, count in cells.items()},
        "Total": sum(count["n"] for count in cells.values()),
    } for stored, cells in cross_tab.items()]


def markdown_value(value, path):
    if not isinstance(value, dict):
        return str(value)
    kind = next(name for name, fields in RESULT_FIELDS if fields <= value.keys())
    if kind == "proportion":
        limits = confidence_limits(value)
        return f"{percent(value)} [{limits}]" if limits else percent(value)
    if kind == "median":
        digits = 0 if path.endswith("age_years") else 1 if path.endswith("PSA_ng_mL") else None
        summary = med_iqr(value, digits)
        return f'{summary}, n={value["N"]}' if summary else "Unavailable"
    if kind in ("difference_in_proportions", "difference_in_medians"):
        point = difference_text(value)
        if not point:
            return "Unavailable"
        sizes = (
            f'{value["n_1"]}/{value["N_1"]} vs {value["n_0"]}/{value["N_0"]}'
            if kind == "difference_in_proportions" else f'n={value["N_1"]} vs {value["N_0"]}'
        )
        return f"{point} [{confidence_limits(value)}], {sizes}"
    if kind == "odds_ratio":
        return f'OR {value["odds_ratio"]:.2f} [{confidence_limits(value, 2)}], {value["events"]}/{value["N"]} events'
    raise ValueError(f"Unexpected summary type {kind}")


def markdown_table(lines, headers, rows):
    lines.append("| " + " | ".join(headers) + " |")
    lines.append("|" + "|".join("---" for _ in headers) + "|")
    lines.extend("| " + " | ".join(str(value) for value in row) + " |" for row in rows)
    lines.append("")


def markdown_matrix(lines, results, heading, columns, rows, *, not_applicable=()):
    """The column prefix and row suffix together identify each estimate."""
    if heading:
        lines.extend((f"### {heading}", ""))
    headers = ["Measure", "JSON key suffix", *(f"{label} `{path}`" for label, path in columns.items())]
    values = []
    for suffix, label in rows.items():
        paths = [f"{prefix}.{suffix}" for prefix in columns.values()]
        values.append((label, f"`{suffix}`", *(
            "—" if path in not_applicable else markdown_value(get_result(results, path), path) for path in paths
        )))
    markdown_table(lines, headers, values)


def markdown_entries(lines, results, heading, keys):
    if heading:
        lines.extend((f"### {heading}", ""))
    markdown_table(lines, ("Measure", "Result", "JSON key"), (
        (label, markdown_value(get_result(results, key), key), f"`{key}`") for key, label in keys.items()
    ))


def group_paths(prefix, *, direct=False):
    return {label: f"{prefix}.{key if direct else GROUP_SUFFIXES[key]}" for key, label in COHORT_HEADERS.items()}


def current_results(results):
    lines = [
        "# Current analysis results", "",
        "Proportions give the number of men with the finding and the denominator. Square brackets "
        "give 95% confidence intervals. Parentheses after medians give the first and third quartiles. "
        "For a grouped table, join the JSON key in the column heading to the row suffix with a dot.", "",
    ]

    def section(key):
        lines.extend((f"## {ANALYSES[key]}", ""))

    section("cohort")
    month_labels = [pd.Period(results["cohort"][key], freq="M").strftime("%B %Y")
                    for key in ("period_start_month", "period_end_month")]
    lines.extend((f"Operations from {month_labels[0]} to {month_labels[1]} "
                  "(`cohort.period_start_month`, `cohort.period_end_month`).", ""))
    columns = group_paths("cohort.descriptive", direct=True)
    characteristic_labels = {
        path: f"{label}, {category.lower() if category == 'Missing' else category}" if category else label
        for path, label, category in characteristic_rows(results["cohort"]["descriptive"]["overall"])
    }
    markdown_matrix(lines, results, "", columns, characteristic_labels)
    markdown_entries(lines, results, "Risk group and cohort exclusions", {
        **{f"cohort.stratum_share.{key}": COHORT_HEADERS[key] for key in STRATA},
        **{f"cohort.risk_group_share.{key}": RISK_LABELS[key] for key in RISK},
        "cohort.US_arm_scan_status_unassessed": "Scan status unassessed in the US arm",
    })

    section("imaging")
    markdown_matrix(lines, results, "Combined risk groups", group_paths("imaging"), IMAGING_LABELS)
    markdown_matrix(lines, results, "Risk groups",
                    {RISK_LABELS[key]: f"imaging.by_risk.{key}" for key in RISK}, IMAGING_LABELS)
    settings = {
        f"{path}.{key}": HOSPITAL_LABELS.get(key, "Missing" if key == "missing" else key)
        for path in ("bone_scan_by_hospital", "bone_scan_by_year", "bone_scan_by_platform")
        for key in with_missing_if_present(results["imaging"][path])
    }
    setting_columns = group_paths("imaging") | {"All men": "imaging"}
    markdown_matrix(lines, results, "Bone scan performed by hospital, year and platform", setting_columns, settings)
    markdown_entries(lines, results, "Low or favourable intermediate risk minus higher risk, percentage points", {
        f"imaging.risk_group_differences_A_minus_B.{key}": label for key, label in DIFFERENCE_LABELS.items()
    })

    section("bone_scan")
    labels = {"registry_recorded": "Bone scan performed",
              **{f"class.{key}": BONE_DEFS[key] for key in BONE_RESULTS}, "normal": "Normal", "abnormal": "Abnormal"}
    markdown_matrix(lines, results, "Combined risk groups", group_paths("bone_scan"), labels)
    markdown_matrix(lines, results, "Risk groups",
                    {RISK_LABELS[key]: f"bone_scan.by_risk.{key}" for key in RISK}, labels)
    model = results["bone_scan"]["adjusted_model"]
    markdown_entries(lines, results, "Adjusted odds of an abnormal bone-scan finding", {
        "bone_scan.adjusted_model.event_fraction": "Abnormal finding among men in the model",
        "bone_scan.adjusted_model.omitted_missing_risk": "Men omitted because risk was not classifiable",
        "bone_scan.adjusted_model.omitted_other_covariates": "Men omitted because another covariate was missing",
        **{f"bone_scan.adjusted_model.estimates.{key}": MODEL_LABELS[key] for key in model["estimates"]},
    })
    if model["status"] != "estimated":
        lines.extend((f'Model status is {model["status"].replace("_", " ")} '
                      '(`bone_scan.adjusted_model.status`).', ""))

    section("pet_with_bone_scan")
    columns = group_paths("pet_with_bone_scan", direct=True)
    markdown_matrix(lines, results, "PET performed by bone-scan finding", columns, {
        "overall.PET_performed": "All men", "among_registry_bone_scans.PET_performed": "Men with a bone scan",
        **{f"by_bone_class.{key}.PET_performed": BONE_DEFS[key] for key in BONE_RESULTS},
        "normal.PET_performed": "Normal", "abnormal.PET_performed": "Abnormal",
        "difference_abnormal_minus_normal": "Abnormal minus normal, percentage points",
    })
    markdown_matrix(lines, results, "Tracer among men with PET", columns,
                    {f"overall.tracer.{key}": key[0].upper() + key[1:] for key in TRACERS})
    markdown_matrix(lines, results, "Skeletal findings among men with PET", columns, {
        f"{subset}.skeletal_result.{key}": f"{name} / {label}"
        for subset, name in (
            ("overall", "All men with PET"), ("among_registry_bone_scans", "With a bone scan"),
            *((f"by_bone_class.{key}", BONE_DEFS[key]) for key in BONE_RESULTS),
            ("normal", "Normal bone scan"), ("abnormal", "Abnormal bone scan"),
        )
        for key, label in PET_SKELETAL_LABELS.items()
    })

    section("skeletal_metastasis")
    labels = {
        "either_modality": "Reported or suspected on either examination",
        "both_modalities": "Reported or suspected on both examinations",
        "bone_scan_SUS": BONE_DEFS["SUS"] + " on bone scan",
        "PET_skeletal_class_2": PET_SKELETAL_LABELS["2"] + " on PET",
        "among_bone_scan_SUS.PET_performed": "PET among men with a suspicious bone scan",
        **{f"among_bone_scan_SUS.skeletal_result.{key}": f"PET with a suspicious bone scan / {label}"
           for key, label in PET_SKELETAL_LABELS.items()},
    }
    markdown_matrix(lines, results, "Combined risk groups", group_paths("skeletal_metastasis"), labels)
    markdown_matrix(lines, results, "Risk groups",
                    {RISK_LABELS[key]: f"skeletal_metastasis.by_risk.{key}" for key in RISK}, labels)
    columns = {label: f"{prefix}.among_PET_skeletal_class_2"
               for label, prefix in group_paths("skeletal_metastasis").items()}
    markdown_matrix(lines, results, "Risk group and bone scan when PET reported or suspected a skeletal metastasis",
                    columns, {
        "bone_scan_performed": "Bone scan performed",
        **{f"risk_group.{key}": label for key, label in RISK_LABELS.items()},
        **{f"registry_bone_class.{key}": label for key, label in BONE_DEFS.items()},
    }, not_applicable=("skeletal_metastasis.by_stratum.A.among_PET_skeletal_class_2.risk_group.higher_stage_missing",))

    section("stratum_A_per_100")
    markdown_entries(lines, results, "", {f"stratum_A_per_100.{key}": label for key, label in PER_100_LABELS.items()})

    section("course")
    lines.extend(("The interval starts on the diagnostic PSA test date. The comparison groups are defined by the "
                  "bone-scan finding.", ""))
    columns = {"All men": "course", **{COHORT_HEADERS[key]: f"course.by_stratum.{key}" for key in STRATA}}
    for subset, name in (("normal", "Normal bone scan"), ("abnormal", "Abnormal bone scan")):
        markdown_matrix(lines, results, name, columns,
                        {f"{subset}.{key}": label for key, label in course_keys(results["course"]).items()})
    markdown_matrix(lines, results, "Difference between men with abnormal and normal scans", columns,
                    COURSE_DIFFERENCE_LABELS)

    section("earlier_period")
    markdown_entries(lines, results, "", {
        f"earlier_period.{path}.documented_bone_scan": f"{site}, {year.lower()}"
        for site, year, path, _ in historical_periods(results["earlier_period"])
    })
    lines.extend(("Reviewed bone-scan findings appear in [Table S5](../tables/Table_S5.csv) and "
                  "[the keyed results](08_earlier_period.csv).", ""))

    section("sensitivity")
    lines.extend(("See [Table S2](../tables/Table_S2.csv) for PET by bone-scan finding across the eight analyses "
                  "and [the keyed results](09_sensitivity.csv) for the full imaging and skeletal result grids.", ""))

    section("class_counts")
    lines.extend(("See [Table S1](../tables/Table_S1.csv) for the findings and "
                  "[Table S6](../tables/Table_S6.csv) for the comparison with reviewed reports. "
                  "[The keyed results](10_class_counts.csv) give the full counts.", ""))

    section("checks")
    lines.extend(("The [checks table](11_checks.csv) gives observed and expected values by key.", ""))

    section("eau_risk_check")
    risk_counts = risk_cross_tab(results["eau_risk_check"])
    markdown_table(lines, tuple(risk_counts[0]), (tuple(row.values()) for row in risk_counts))
    lines.extend(("Cells give counts from `eau_risk_check.cross_tab_stored_by_rebuilt`. "
                  "Rows give stored risk and columns give rebuilt risk.", ""))
    markdown_entries(lines, results, "", {
        "eau_risk_check.differ": "Men assigned to different groups",
        "eau_risk_check.differ_both_classifiable": "Different group among men classifiable by both methods",
        "eau_risk_check.stored_only_classifiable": "Only the stored group was classifiable",
        "eau_risk_check.rebuilt_only_classifiable": "Only the rebuilt group was classifiable",
    })
    return "\n".join(lines)


def options():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--database", type=Path, default=DATABASE)
    parser.add_argument("--out", type=Path, default=ROOT,
                        help="Project directory under which results/ and tables/ are written.")
    return parser.parse_args()


def main():
    args = options()
    started = datetime.now(timezone.utc)
    run_start = perf_counter()
    checks = {}
    data, earlier, usa = prepare_data(args.database, checks)
    results = analyze(data, earlier, usa, checks)
    with args.database.open("rb") as handle:
        database_sha256 = hashlib.file_digest(handle, "sha256").hexdigest()

    results_dir, tables_dir = args.out / "results", args.out / "tables"
    for directory in (results_dir, tables_dir):
        directory.mkdir(parents=True, exist_ok=True)
    for number, section in enumerate(ANALYSES, start=1):
        write_csv(results_dir / f"{number:02d}_{section}.csv", CSV_COLUMNS,
                  result_rows(results[section], section))
    cross_tab = risk_cross_tab(results["eau_risk_check"])
    write_csv(results_dir / "eau_risk_rebuilt_vs_stored.csv", tuple(cross_tab[0]), cross_tab)
    table_one(tables_dir, results)
    table_two(tables_dir, results)
    table_three(tables_dir, results)
    table_rule_counts(tables_dir, results)
    table_sensitivity(tables_dir, results)
    table_model(tables_dir, results["bone_scan"]["adjusted_model"])
    table_course(tables_dir, results)
    table_historical(tables_dir, results["earlier_period"])
    table_agreement(tables_dir, results)

    write_json(results_dir / "results.json", results)
    persisted = json.loads((results_dir / "results.json").read_text(encoding="utf-8"))
    write_text(results_dir / "CURRENT_RESULTS.md", current_results(persisted))
    write_json(results_dir / "environment.json", {
        "python": platform.python_version(),
        "packages": {name: version(name) for name in ("duckdb", "numpy", "pandas", "scipy", "statsmodels",
                                                     "matplotlib", "pillow")},
        "database_sha256": database_sha256,
        "analysis_started_utc": started.isoformat(timespec="seconds"),
        "analysis_completed_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "elapsed_seconds": precise(perf_counter() - run_start),
    })
    for name, item in checks.items():
        if item["status"] == "differs":
            print(f'Check differs: {name} ({item["observed"]}; expected {item["expected"]})')
    print(f'Wrote aggregate results for {len(data)} men and earlier-period counts for {len(earlier)} men.')


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Aggregate the clinical-record check of imaging dates, reasons and whole-body MRI.

Reads four study-coded tables in source_check/ (one row per man, days counted from the
operation, no identifiers) and writes results/source_check.json with counts only.
request_men.csv lists the men by the registry classes of the main analysis; part_B.csv
and part_C.csv hold what the hospital and clinic records state, and pet_suspected_men.csv
what they state for the men in whom PET reported or suspected a skeletal metastasis.
"""
import csv
import json
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "source_check"
ORDERS = ("bone_scan_first", "pet_first", "same_day", "unknown")


def rows(name):
    with (SOURCE / name).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def proportion(n, total):
    pct = None
    if total:
        pct = float((Decimal(100 * n) / Decimal(total)).quantize(Decimal("0.000001"), rounding=ROUND_HALF_UP))
    return {"n": n, "N": total, "pct": pct}


def number(value):
    return float(value) if value not in ("", None) else None


def order_summary(men):
    with_pet = [man for man in men if man["pet"] == "True"]
    dated = [man for man in with_pet if man["order"] in ORDERS[:3]]
    return {
        "men": len(men),
        "men_with_records": sum(man["source_type"] not in ("", "no_documents") for man in men),
        "men_with_registry_PET": len(with_pet),
        "both_examinations_dated": proportion(len(dated), len(with_pet)),
        "bone_scan_first": proportion(sum(man["order"] == "bone_scan_first" for man in dated), len(dated)),
        "PET_first": proportion(sum(man["order"] == "pet_first" for man in dated), len(dated)),
        "same_day": proportion(sum(man["order"] == "same_day" for man in dated), len(dated)),
        "PET_before_operation_dated": proportion(
            sum((number(man["pet_days_before_surgery"]) or 0) > 0 for man in with_pet), len(with_pet)),
        "only_dated_PET_after_operation": proportion(
            sum((number(man["pet_days_before_surgery"]) or 0) < 0 for man in with_pet), len(with_pet)),
        "PET_before_operation_dated_without_registry_PET": proportion(
            sum((number(man["pet_days_before_surgery"]) or 0) > 0 for man in men if man["pet"] != "True"),
            len(men) - len(with_pet)),
        "note_names_scan_as_reason_for_PET": proportion(
            sum(man["pet_reason_names_bone_scan"] == "yes" for man in with_pet), len(with_pet)),
        "note_gives_other_reason_for_PET": proportion(
            sum(man["pet_reason_names_bone_scan"] == "no" for man in with_pet), len(with_pet)),
        "other_imaging_of_finding_documented": proportion(
            sum(man["other_imaging"] not in ("", "none_documented") for man in men), len(men)),
        "reason_for_scan_recorded": proportion(
            sum(man["scan_indication_recorded"] not in ("", "not_stated") for man in men), len(men)),
        "reason_staging_workup": proportion(
            sum(man["scan_indication_recorded"] == "routine_staging" for man in men), len(men)),
        "reason_symptom": proportion(sum(man["scan_indication_recorded"] == "symptom" for man in men), len(men)),
    }


def main():
    requested = rows("request_men.csv")
    registry = {part: {man["master_patient_id"]: man for man in requested if man["part"].startswith(part)}
                for part in ("A", "B", "C")}
    part_b = {man["master_patient_id"]: man for man in rows("part_B.csv")}
    part_c = {man["master_patient_id"]: man for man in rows("part_C.csv")}
    assert set(part_b) == set(registry["B"]) and len(part_b) == 54, "part B does not match the requested men"
    assert set(part_c) == set(registry["C"]) and len(part_c) == 82, "part C does not match the requested men"

    men = []
    for key, source in part_c.items():
        listed = registry["C"][key]
        assert source["stratum"] == listed["stratum"] and source["bone_class"] == listed["bone_class"], key
        assert source["order"] in ORDERS, key
        scan, pet = number(source["bone_scan_days_before_surgery"]), number(source["pet_days_before_surgery"])
        if source["order"] != "unknown":
            assert scan is not None and pet is not None and pet > 0, key
            expected = "bone_scan_first" if scan > pet else "pet_first" if scan < pet else "same_day"
            assert source["order"] == expected, key
        elif scan is not None and pet is not None:
            assert pet < 0, key  # a PET documented only after the operation gives no order
        men.append({**source, "pet": listed["pet"]})
    assert all(man["order"] == "unknown" for man in men if man["pet"] != "True"), "dated order without registry PET"

    suspected = rows("pet_suspected_men.csv")
    assert set(registry["A"]) <= {man["master_patient_id"] for man in suspected} and len(suspected) == 4
    robot = list(part_b.values())
    with_records = [man for man in robot if man["bone_scan_documented"] != "no_documents"]
    assert {man["staging_basis_stated"] for man in with_records} <= {
        "pet_named", "pet_ordered_only", "registry_pet_only", "none"}, "unknown staging basis"
    assert all(man["bone_scan_documented"] in ("yes", "no") for man in with_records)
    results = {
        "abnormal_bone_scan": {
            "overall": order_summary(men),
            "A": order_summary([man for man in men if man["stratum"] == "A"]),
            "B": order_summary([man for man in men if man["stratum"] == "B"]),
        },
        "robot_assisted_without_registry_bone_scan": {
            "men": len(robot),
            "men_with_records": len(with_records),
            "bone_scan_before_operation_documented": proportion(
                sum(man["bone_scan_documented"] == "yes" for man in with_records), len(with_records)),
            "PET_before_operation_reported": proportion(
                sum(man["staging_basis_stated"] == "pet_named" for man in with_records), len(with_records)),
            "PET_referral_only": proportion(
                sum(man["staging_basis_stated"] == "pet_ordered_only" for man in with_records), len(with_records)),
            "PET_in_registry_only": proportion(
                sum(man["staging_basis_stated"] == "registry_pet_only" for man in with_records), len(with_records)),
            "no_staging_examination_named": proportion(
                sum(man["staging_basis_stated"] == "none" for man in with_records), len(with_records)),
            "whole_body_MRI_documented": proportion(
                sum(man["whole_body_mri_documented"] == "yes" for man in with_records), len(with_records)),
        },
        "PET_with_skeletal_metastasis_reported_or_suspected": {
            "men": len(suspected),
            "without_registry_bone_scan": sum(man["registry_bone_class"] == "NOENTRY" for man in suspected),
            "no_bone_scan_before_operation_documented": sum(
                man["scan_report_conclusion"] == "no_scan" for man in suspected),
            "registry_focal_uptake_without_conclusion": sum(man["registry_bone_class"] == "FOC" for man in suspected),
            "scan_report_may_be_metastases": sum(man["scan_report_conclusion"] == "may_be_metastases" for man in suspected),
            "scan_report_disseminated_disease": sum(
                man["scan_report_conclusion"] == "disseminated_disease" for man in suspected),
            "laparoscopic": sum(man["operation"] == "laparoscopic" for man in suspected),
            "spine_MRI_ordered_result_not_recorded": sum(
                man["assessment_before_operation"] == "spine_mri_ordered_result_not_recorded" for man in suspected),
            "no_assessment_before_operation_recorded": sum(
                man["assessment_before_operation"] == "none_documented" for man in suspected),
        },
    }
    target = ROOT / "results" / "source_check.json"
    target.write_text(json.dumps(results, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(results, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()

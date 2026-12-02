#!/usr/bin/env python3
"""Render both manuscript figures from the aggregate results JSON."""

import argparse
import json
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from PIL import Image


ROOT = Path(__file__).resolve().parent.parent
WIDTH = 174 / 25.4
DPI = 300
INK = "#1D2933"
MUTED = "#465564"
ACCENT = "#185078"
SIDE_RULE = "#8796A1"
PATTERNS = {
    "bone_scan_only": ("Bone scan only", "#0072B2"),
    "bone_scan_and_pet": ("Bone scan and PET", "#E69F00"),
    "pet_only": ("PET only", "#282D32"),
    "neither": ("Neither", "#C4E4F0"),
}
RISK_LABELS = {
    "low": "Low\n",
    "favourable_intermediate": "Favourable\nintermediate",
    "unfavourable_intermediate": "Unfavourable\nintermediate",
    "high": "High\n",
    "locally_advanced": "Locally\nadvanced",
    "higher_stage_missing": "Higher risk, stage\nnot recorded",
    "not_classifiable": "Not\nclassifiable",
}
ABNORMAL_FINDINGS = {
    "EQV": "Equivocal",
    "FOC": "Focal uptake without a conclusion",
    "SUS": "Suspicious for metastasis",
}
PET_RESULTS = {
    "0": "No skeletal lesion",
    "1": "Equivocal skeletal lesion",
    "2": "Skeletal metastasis reported or suspected",
    "NA": "No result recorded",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "pdf.fonttype": 42,
    "savefig.dpi": DPI,
    "axes.formatter.use_locale": False,
})


def save(figure, output, name):
    figure.savefig(output / f"{name}.pdf", dpi=DPI, facecolor="white",
                   metadata={"CreationDate": None, "ModDate": None})
    png = output / f"{name}.png"
    figure.savefig(png, dpi=DPI, facecolor="white")
    with Image.open(png) as rendered, rendered.convert("RGB") as rgb:
        rgb.save(output / f"{name}.tiff", compression="tiff_lzw", dpi=(DPI, DPI))
    plt.close(figure)


def guideline_bracket(axis, start, stop, text):
    axis.plot((start, start, stop, stop), (105, 109, 109, 105), color=MUTED, lw=0.85)
    axis.text((start + stop) / 2, 112, text, ha="center", va="bottom", color=INK, fontsize=8.4)


def imaging_figure(results, output):
    groups = results["imaging"]["by_risk"]
    figure, axis = plt.subplots(figsize=(WIDTH, 3.35))
    figure.subplots_adjust(left=0.082, right=0.978, top=0.955, bottom=0.270)
    x = range(len(RISK_LABELS))
    men = [groups[risk]["men"] for risk in RISK_LABELS]
    bottom = [0.0] * len(men)
    for risk in RISK_LABELS:
        group = groups[risk]
        assert sum(item["n"] for item in group["pattern"].values()) == group["men"]
    for key, (label, colour) in PATTERNS.items():
        heights = [100 * groups[risk]["pattern"][key]["n"] / total if total else 0
                   for risk, total in zip(RISK_LABELS, men, strict=True)]
        axis.bar(x, heights, width=0.70, bottom=bottom, color=colour, label=label,
                 edgecolor="white", linewidth=0.25)
        bottom = [previous + height for previous, height in zip(bottom, heights, strict=True)]

    axis.set_xticks(x, [f"{label}\n(n={total})" for label, total in zip(RISK_LABELS.values(), men, strict=True)],
                    fontsize=8.2, linespacing=1.18)
    axis.set_yticks((0, 25, 50, 75, 100))
    axis.set_ylim(0, 121)
    axis.set_xlim(-0.5, len(RISK_LABELS) - 0.5)
    axis.set_ylabel("Men (%)", labelpad=4)
    axis.tick_params(axis="both", length=0)
    axis.tick_params(axis="x", pad=6)
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="#D9E0E6", linewidth=0.55)
    for spine in ("left", "right", "top"):
        axis.spines[spine].set_visible(False)
    axis.spines["bottom"].set_color(SIDE_RULE)
    axis.spines["bottom"].set_linewidth(0.65)
    guideline_bracket(axis, -0.35, 1.35, "Guideline: no staging imaging")
    guideline_bracket(axis, 1.65, 5.35, "Guideline: staging imaging")
    handles, labels = axis.get_legend_handles_labels()
    legend = figure.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.53, 0.016), ncol=4,
                           frameon=False, fontsize=8.4, handlelength=1.4, columnspacing=1.55)
    figure.canvas.draw()
    boxes = [label.get_window_extent() for label in axis.get_xticklabels()]
    assert all(left.x1 < right.x0 for left, right in zip(boxes, boxes[1:])), "Risk labels overlap"
    assert legend.get_window_extent().y1 < min(box.y0 for box in boxes), "Legend overlaps risk labels"
    save(figure, output, "Figure_1")


def flow_box(axis, bounds, *, primary=True):
    left, bottom, width, height = bounds
    axis.add_patch(FancyBboxPatch(
        (left, bottom), width, height, boxstyle="round,pad=0,rounding_size=0.06",
        linewidth=1.1 if primary else 0.8, edgecolor=ACCENT if primary else SIDE_RULE,
        facecolor="#EAF3F9" if primary else "#F7F8FA", zorder=2,
    ))


def centred_text(axis, bounds, title, *, primary=True, detail=None):
    left, bottom, width, height = bounds
    x, y = left + width / 2, bottom + height / 2
    axis.text(x, y + (0.088 if detail else 0), title, ha="center", va="center",
              fontsize=9.5 if primary else 8.6, fontweight="bold" if primary else "normal")
    if detail:
        axis.text(x, y - 0.095, detail, ha="center", va="center", fontsize=8.5, color=MUTED)


def flow_line(axis, start, stop, *, primary=True):
    axis.add_patch(FancyArrowPatch(
        start, stop, arrowstyle="-|>", mutation_scale=8, shrinkA=0, shrinkB=0,
        linewidth=1.15 if primary else 0.85, color=ACCENT if primary else SIDE_RULE, zorder=1,
    ))


def branch(axis, parent, main, side):
    left, bottom, width, _ = parent
    x = left + width / 2
    main_x, main_top = main[0] + main[2] / 2, main[1] + main[3]
    side_x, side_top = side[0] + side[2] / 2, side[1] + side[3]
    joint = (bottom + main_top) / 2
    axis.plot((x, x, main_x), (bottom, joint, joint), color=ACCENT, linewidth=1.15, zorder=1)
    axis.plot((x, side_x), (joint, joint), color=SIDE_RULE, linewidth=0.85, zorder=1)
    flow_line(axis, (main_x, joint), (main_x, main_top))
    flow_line(axis, (side_x, joint), (side_x, side_top), primary=False)


def percent(result, digits=0):
    """Percentage of a stored proportion, rounded half up as in the tables."""
    quantum = Decimal(1).scaleb(-digits)
    return f"{Decimal(repr(float(result['pct']))).quantize(quantum, rounding=ROUND_HALF_UP)}%"


def count_group(result, categories):
    return [(label, result[key]["n"]) for key, label in categories.items()]


def display_list(axis, bounds, title, rows, *, spacing=0.154):
    left, bottom, width, height = bounds
    text_left, text_right = left + 0.17, left + width - 0.17
    title_y = bottom + height - 0.19
    axis.text(text_left, title_y, title, va="center", fontweight="bold", fontsize=9.5)
    for i, (label, count) in enumerate(rows):
        y = title_y - 0.20 - spacing * i
        axis.text(text_left, y, label, va="center", fontsize=8.7)
        axis.text(text_right, y, str(count), ha="right", va="center", fontsize=8.7)


def flow_figure(results, output):
    imaging = results["imaging"]["by_stratum"]["A"]
    scan = results["bone_scan"]["by_stratum"]["A"]
    pet = results["pet_with_bone_scan"]["A"]
    total = imaging["men"]
    scanned = scan["registry_recorded"]["n"]
    no_scan_pet = imaging["PET_among_men_without_bone_scan"]
    not_scanned = no_scan_pet["N"]
    normal, abnormal = scan["normal"]["n"], scan["abnormal"]["n"]
    normal_pet = pet["normal"]["PET_performed"]["n"]
    abnormal_pet = pet["abnormal"]["PET_performed"]["n"]
    abnormal_no_pet = pet["abnormal"]["PET_not_performed"]["n"]
    abnormal_findings = count_group(scan["class"], ABNORMAL_FINDINGS)
    pet_results = count_group(pet["abnormal"]["skeletal_result"], PET_RESULTS)

    assert scanned + not_scanned == total == imaging["bone_scan_performed"]["N"]
    assert sum(imaging["pattern"][name]["n"] for name in ("pet_only", "neither")) == not_scanned
    assert imaging["pattern"]["pet_only"]["n"] == no_scan_pet["n"]
    assert normal + abnormal == scanned
    assert sum(scan["class"][key]["n"] for key in ("NEG", "BEN")) == normal
    assert sum(count for _, count in abnormal_findings) == abnormal
    assert normal_pet + pet["normal"]["PET_not_performed"]["n"] == normal
    assert abnormal_pet + abnormal_no_pet == abnormal
    assert sum(count for _, count in pet_results) == abnormal_pet
    assert all(pet["abnormal"]["skeletal_result"][key]["N"] == abnormal_pet for key in PET_RESULTS)

    shown_results = [(label, count) for label, count in pet_results if count]
    drop = 0.18 * (len(pet_results) - len(shown_results))
    height = 4.77 - drop
    figure = plt.figure(figsize=(WIDTH, height))
    axis = figure.add_axes((0, 0, 1, 1), xlim=(0, WIDTH), ylim=(0, height))
    axis.axis("off")

    left, width, side_left, side_width = 0.28, 3.83, 4.40, WIDTH - 4.68
    root = (left, 4.26 - drop, WIDTH - 2 * left, 0.36)
    bone = (left, 3.55 - drop, width, 0.39)
    no_bone = (side_left, 3.49 - drop, side_width, 0.45)
    abnormal_box = (left, 2.37 - drop, width, 0.85)
    normal_box = (side_left, 2.77 - drop, side_width, 0.45)
    pet_box = (left, 1.66 - drop, width, 0.39)
    no_pet = (side_left, 1.66 - drop, side_width, 0.39)
    result_box = (left, 0.25, width, 1.10 - drop)
    branch(axis, root, bone, no_bone)
    branch(axis, bone, abnormal_box, normal_box)
    branch(axis, abnormal_box, pet_box, no_pet)
    x = left + width / 2
    flow_line(axis, (x, pet_box[1]), (x, result_box[1] + result_box[3]))

    for bounds in (root, bone, abnormal_box, pet_box, result_box):
        flow_box(axis, bounds)
    for bounds in (no_bone, normal_box, no_pet):
        flow_box(axis, bounds, primary=False)
    centred_text(axis, root, f"{total} men at low or favourable intermediate risk")
    centred_text(axis, bone, f"Bone scan recorded: {scanned} ({percent(scan['registry_recorded'])})")
    centred_text(axis, no_bone, f"No bone scan recorded: {not_scanned}", primary=False,
                 detail=f"(PET in {no_scan_pet['n']})")
    centred_text(axis, normal_box, f"Normal: {normal}", primary=False,
                 detail=f"(PET in {normal_pet}, {percent(pet['normal']['PET_performed'])})")
    display_list(axis, abnormal_box, f"Abnormal: {abnormal} ({percent(scan['abnormal'], 1)})", abnormal_findings)
    centred_text(axis, pet_box, f"PET recorded: {abnormal_pet} ({percent(pet['abnormal']['PET_performed'])})")
    centred_text(axis, no_pet, f"No PET recorded: {abnormal_no_pet}", primary=False)
    display_list(axis, result_box, "PET skeletal result", shown_results, spacing=0.179)
    save(figure, output, "Figure_2")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT,
                        help="Project directory with results/ and figures/.")
    args = parser.parse_args()
    with (args.out / "results" / "results.json").open(encoding="utf-8") as source:
        results = json.load(source)
    directory = args.out / "figures"
    directory.mkdir(parents=True, exist_ok=True)
    imaging_figure(results, directory)
    flow_figure(results, directory)
    print("Wrote both figures as PDF, PNG and LZW TIFF at 174 mm.")


if __name__ == "__main__":
    main()

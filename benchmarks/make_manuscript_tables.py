"""
Generate the manuscript tables from the benchmark result files.

Every number in the manuscript tables is produced here and nowhere else. The
previous draft's tables were typed by hand and had drifted from the data that
produced them: four GC values in the exo-probe table did not match the CSV the
benchmark had written.

Each table is written to its own Markdown file with no caption. Captions are
prose and belong to the manuscript; keeping them out of this script stops
internal analysis notes from leaking into a submission. Those notes, and every
figure the text quotes, go to manuscript_figures.json instead.

Outputs (in --out-dir):
    table_1.md   placement solution space and probe lengths selected
    table_2.md   exo-probe placement performance
    table_S1.md  PrimedRPA placement gap, pooled
    table_S2.md  PrimedRPA placement gap, per locus
    table_S3.md  primer candidate selection against Primer3 rank 0
    table_S4.md  throughput
    table_S5.md  curated reference loci
    manuscript_figures.json

Usage:
    python benchmarks/make_manuscript_tables.py --out-dir <dir>
"""

from __future__ import annotations

import argparse
import csv
import json
import statistics
from pathlib import Path
from typing import Any, Dict, List, Optional

BENCH_DIR = Path(__file__).resolve().parent
RESULTS_DIR = BENCH_DIR / "results"
PROVENANCE = BENCH_DIR / "reference_loci.json"

# TwistAmp geometry: abasic site >= THF_MIN nt from the 5' end and leaving
# >= MIN_DOWNSTREAM nt behind it, so admissible positions are [30, L - 16].
THF_MIN = 30
MIN_DOWNSTREAM = 15
EN_DASH = "–"

SETS = [("curated", "Curated (n = 36)"), ("expanded", "Expanded (n = 150)")]


def read_csv(name: str) -> Optional[List[Dict[str, str]]]:
    path = RESULTS_DIR / name
    if not path.exists():
        return None
    return list(csv.DictReader(path.open(encoding="utf-8")))


def read_json(name: str) -> Optional[Dict[str, Any]]:
    path = RESULTS_DIR / name
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def md_table(headers: List[str], rows: List[List[Any]]) -> str:
    out = ["| " + " | ".join(headers) + " |",
           "|" + "|".join("---" for _ in headers) + "|"]
    for row in rows:
        out.append("| " + " | ".join(str(cell) for cell in row) + " |")
    return "\n".join(out) + "\n"


def span(low: Any, high: Any) -> str:
    return f"{low}" if low == high else f"{low}{EN_DASH}{high}"


def pct(part: int, whole: int) -> str:
    return f"{part} ({100 * part / whole:.1f}%)" if whole else "0"


def admissible_thf(length: int) -> range:
    return range(THF_MIN, length - MIN_DOWNSTREAM)


def probe_csv(key: str) -> str:
    return "raa_probes.csv" if key == "curated" else "raa_probes_expanded.csv"


def h2h_csv(key: str) -> str:
    return "head_to_head.csv" if key == "curated" else "head_to_head_expanded.csv"


def thr_json(key: str) -> str:
    return "throughput.json" if key == "curated" else "throughput_expanded.json"


def table_1(figures: Dict[str, Any]) -> str:
    chosen: Dict[str, Dict[int, int]] = {}
    violations: List[str] = []
    for key, _ in SETS:
        counts: Dict[int, int] = {}
        for row in read_csv(probe_csv(key)) or []:
            if row["probe_designed"] != "True":
                continue
            length, thf = int(row["probe_length_nt"]), int(row["thf_index_5prime"])
            counts[length] = counts.get(length, 0) + 1
            if thf not in admissible_thf(length):
                violations.append(f"{row['locus_id']}: L={length} THF={thf}")
        chosen[key] = counts

    rows = []
    for length in range(46, 53):
        window = admissible_thf(length)
        rows.append([length, span(window.start, window.stop - 1), len(window),
                     *(chosen[key].get(length, 0) for key, _ in SETS)])
    figures["geometry"] = {
        "probes_checked": sum(sum(c.values()) for c in chosen.values()),
        "violations": violations,
        "lengths_selected": chosen,
    }
    return md_table(
        ["Probe length (nt)", "Admissible abasic-site positions", "Positions (n)",
         *(f"Probes selected, {label.split(' (')[0].lower()}" for _, label in SETS)],
        rows,
    )


def table_2(figures: Dict[str, Any]) -> str:
    rows = []
    for key, label in SETS:
        data = read_csv(probe_csv(key))
        if not data:
            continue
        designed = [r for r in data if r["probe_designed"] == "True"]
        compliant = [r for r in designed if r["twistamp_compliant"] == "True"]
        substituted = [r for r in designed if r["label_mismatches"] != "0"]
        thf = [int(r["thf_index_5prime"]) for r in designed]
        tm = [float(r["probe_tm_c"]) for r in designed]
        runtime = [float(r["runtime_ms"]) for r in data]
        summary = {
            "loci": len(data), "designed": len(designed),
            "compliant": len(compliant), "label_substituted": len(substituted),
            "thf_min": min(thf), "thf_max": max(thf),
            "tm_median": round(statistics.median(tm), 1),
            "runtime_median_ms": round(statistics.median(runtime), 1),
            "not_designed": [r["locus_id"] for r in data if r["probe_designed"] != "True"],
        }
        figures.setdefault("placement", {})[key] = summary
        rows.append([label, pct(len(designed), len(data)),
                     pct(len(compliant), len(data)), len(substituted),
                     span(min(thf), max(thf)), summary["tm_median"],
                     summary["runtime_median_ms"]])
    return md_table(
        ["Locus set", "Probes designed", "TwistAmp-compliant",
         "Label substitutions", "Abasic-site position (nt)",
         "Median probe Tm (°C)", "Median time (ms)"],
        rows,
    )


def tables_primedrpa(figures: Dict[str, Any]) -> tuple:
    comparison = read_json("primedrpa_comparison.json")
    if not comparison:
        return "", ""
    reports = comparison["reports"]
    probes = sum(r["distinct_probes"] for r in reports)
    any_ok = sum(r["with_any_compliant_placement"] for r in reports)
    none_ok = sum(r["with_no_compliant_placement"] for r in reports)
    first_ok = sum(r["first_site_compliant"] for r in reports)
    zero_loci = sum(1 for r in reports if r["first_site_compliant"] == 0)
    figures["primedrpa"] = {
        "loci": len(reports), "sets": sum(r["probe_sets_returned"] for r in reports),
        "distinct_probes": probes, "any_compliant": any_ok, "no_compliant": none_ok,
        "first_site_compliant": first_ok, "loci_zero_first_site": zero_loci,
        "parameters": comparison.get("primedrpa_parameters"),
        "note": comparison.get("note"),
    }
    def summarise(reps: List[Dict[str, Any]]) -> Dict[str, int]:
        return {
            "loci": len(reps),
            "sets": sum(r["probe_sets_returned"] for r in reps),
            "probes": sum(r["distinct_probes"] for r in reps),
            "any": sum(r["with_any_compliant_placement"] for r in reps),
            "none": sum(r["with_no_compliant_placement"] for r in reps),
            "first": sum(r["first_site_compliant"] for r in reps),
            "zero": sum(1 for r in reps if r["first_site_compliant"] == 0),
        }

    main = summarise(reports)
    columns = [("Main analysis", main)]
    sensitivity = read_json("primedrpa_sensitivity_dimer60.json")
    if sensitivity:
        sens = summarise(sensitivity["reports"])
        figures["primedrpa_sensitivity"] = {**sens,
                                            "parameters": sensitivity.get("primedrpa_parameters")}
        columns.append(("Sensitivity analysis", sens))

    def col(key: str, fmt) -> List[str]:
        return [fmt(c) for _, c in columns]

    pooled = md_table(["Measure", *(name for name, _ in columns)], [
        ["Loci", *col("loci", lambda c: c["loci"])],
        ["Dimerisation threshold", *(["40% (default)", "60%"][: len(columns)])],
        ["Primer/probe sets returned", *col("sets", lambda c: c["sets"])],
        ["Distinct probe sequences", *col("probes", lambda c: c["probes"])],
        ["Admitting at least one compliant placement",
         *col("any", lambda c: pct(c["any"], c["probes"]))],
        ["Admitting no compliant placement",
         *col("none", lambda c: pct(c["none"], c["probes"]))],
        ["Compliant at the site identified by the tool's own rule",
         *col("first", lambda c: pct(c["first"], c["probes"]))],
        ["Loci with no probe compliant at that site",
         *col("zero", lambda c: f"{c['zero']} of {c['loci']}")],
    ])
    per_locus = md_table(
        ["Locus", "Sets", "Distinct probes", "Compliant placement exists",
         "No compliant placement", "Compliant at tool's own site"],
        [[r["source"].replace("_Output_Sets.csv", "").replace("_", " "),
          r["probe_sets_returned"], r["distinct_probes"],
          r["with_any_compliant_placement"], r["with_no_compliant_placement"],
          r["first_site_compliant"]]
         for r in sorted(reports, key=lambda r: r["source"])],
    )
    return pooled, per_locus


def table_s3(figures: Dict[str, Any]) -> str:
    rows = []
    for key, label in SETS:
        data = read_csv(h2h_csv(key))
        if not data:
            continue

        def worst(row: Dict[str, str], prefix: str) -> float:
            return min(float(row[f"{prefix}_heterodimer_dg"]),
                       float(row[f"{prefix}_hairpin_fwd_dg"]),
                       float(row[f"{prefix}_homodimer_fwd_dg"]))

        changed = [r for r in data if r["selection_changed_vs_naive"] == "True"]
        fails = [r for r in data if r["naive_passes_qc"] == "False"]
        rescued = [r for r in fails if r["quality_passes_qc"] == "True"]
        deltas = [worst(r, "quality") - worst(r, "naive") for r in changed]
        better = sum(1 for d in deltas if d > 0)
        worse = sum(1 for d in deltas if d < 0)
        same = len(deltas) - better - worse
        figures.setdefault("selection", {})[key] = {
            "loci": len(data), "changed": len(changed), "naive_fails": len(fails),
            "rescued": len(rescued), "dg_median": round(statistics.median(deltas), 2),
            "better": better, "same": same, "worse": worse,
        }
        rows.append([label, pct(len(changed), len(data)), pct(len(fails), len(data)),
                     f"{len(rescued)} of {len(fails)}",
                     f"+{statistics.median(deltas):.2f}",
                     f"{better} / {same} / {worse}"])
    return md_table(
        ["Locus set", "Selection differs from Primer3 rank 0",
         "Primer3 rank-0 pair fails thresholds", "Of those, compliant pair selected",
         "Median change in worst duplex ΔG (kcal/mol)",
         "ΔG better / unchanged / worse"],
        rows,
    )


def table_s4(figures: Dict[str, Any]) -> str:
    rows = []
    for key, label in SETS:
        data = read_json(thr_json(key))
        if not data:
            continue
        cold = data["cold_pass"]
        figures.setdefault("throughput", {})[key] = {
            "design_rate_pct": cold["design_rate_pct"],
            "mean_ms": cold["mean_ms_per_locus"],
            "assays_per_second": cold["assays_per_second"],
            "python": data["environment"]["python"],
            # Kept for the record only: the memoisation layer is not wired into
            # the thermodynamic path, so no caching benefit may be claimed.
            "cache_speedup_internal": data["cache_speedup_factor"],
        }
        rows.append([label, f"{cold['design_rate_pct']:.0f}%",
                     cold["mean_ms_per_locus"], cold["assays_per_second"]])
    return md_table(["Locus set", "Design success", "Mean time per locus (ms)",
                     "Assays per second"], rows)


def table_s5() -> str:
    if not PROVENANCE.exists():
        return ""
    loci = json.loads(PROVENANCE.read_text(encoding="utf-8"))["loci"]
    return md_table(
        ["Locus", "Category", "Organism", "Target", "Accession", "GC (%)"],
        [[l["id"].replace("_", " "), l["category"], l["organism"], l["gene_label"],
          l["accession_retrieved"], f"{l['gc_pct']:.1f}"] for l in loci],
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=RESULTS_DIR)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    figures: Dict[str, Any] = {}
    pooled, per_locus = tables_primedrpa(figures)
    tables = {
        "table_1.md": table_1(figures),
        "table_2.md": table_2(figures),
        "table_S1.md": pooled,
        "table_S2.md": per_locus,
        "table_S3.md": table_s3(figures),
        "table_S4.md": table_s4(figures),
        "table_S5.md": table_s5(),
    }
    for name, body in tables.items():
        if body:
            (args.out_dir / name).write_text(body, encoding="utf-8", newline="\n")
            print(f"wrote {name}")
    (args.out_dir / "manuscript_figures.json").write_text(
        json.dumps(figures, indent=2), encoding="utf-8", newline="\n")
    print("wrote manuscript_figures.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

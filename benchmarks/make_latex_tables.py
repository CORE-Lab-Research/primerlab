"""
Emit LaTeX table fragments for the manuscript, from the benchmark results.

Tables 1 and 2 keep the shape of the original submitted manuscript: one row per
pathogen target. Their numbers now come from the verified reference loci rather
than from sequences typed into a script. The remaining tables cover the wider
locus sets and the PrimedRPA comparison added since.

Every fragment is a bare `tabular` wrapped in \\begin{table}, so main.tex only
has to \\input it.

Usage:
    python benchmarks/make_latex_tables.py --out-dir <project>/tables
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

THF_MIN, MIN_DOWNSTREAM = 30, 15

# The five targets of the original manuscript, in its order.
HEADLINE = [
    ("SARS-CoV-2_N_Gene", "SARS-CoV-2", "Nucleocapsid (N)"),
    ("Dengue_Virus_1_NS1", "Dengue virus 1", "NS1"),
    ("Influenza_A_M1", "Influenza A", "Matrix protein 1 (M1)"),
    ("Mpox_Virus_F3L", "Mpox virus", "OPG054"),
    ("M_tuberculosis_IS6110", r"\textit{M. tuberculosis}", "IS\\textit{6110}"),
]


def esc(text: str) -> str:
    for a, b in (("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#")):
        text = text.replace(a, b)
    return text


def read_csv(name: str) -> Optional[List[Dict[str, str]]]:
    path = RESULTS_DIR / name
    return list(csv.DictReader(path.open(encoding="utf-8"))) if path.exists() else None


def read_json(name: str) -> Optional[Dict[str, Any]]:
    path = RESULTS_DIR / name
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None


def table(label: str, caption: str, colspec: str, header: List[str],
          rows: List[List[Any]], note: str = "", star: bool = False,
          size: str = "small") -> str:
    env = "table*" if star else "table"
    out = [f"\\begin{{{env}}}[htbp]", "\\centering",
           f"\\caption{{{caption}}}", f"\\label{{{label}}}",
           f"\\{size}", "\\setlength{\\tabcolsep}{4pt}",
           f"\\begin{{tabular}}{{{colspec}}}", "\\toprule",
           " & ".join(header) + r" \\", "\\midrule"]
    out += [" & ".join(str(c) for c in row) + r" \\" for row in rows]
    out += ["\\bottomrule", "\\end{tabular}"]
    if note:
        width = r"\textwidth" if star else r"\linewidth"
        out.append(f"\\begin{{minipage}}{{{width}}}\\vspace{{2pt}}\\footnotesize {note}\\end{{minipage}}")
    out.append(f"\\end{{{env}}}")
    return "\n".join(out) + "\n"


def qc_comment(row: Dict[str, str]) -> str:
    """One-line thermodynamic observation, as the original table carried."""
    rejected = float(row["qc_rejection_rate_pct"])
    het = float(row["quality_heterodimer_dg"])
    hair = float(row["quality_hairpin_fwd_dg"])
    if rejected >= 25:
        return "Dimer risk"
    if het <= -6.0 or hair <= -6.0:
        return "Marginal"
    if rejected == 0:
        return "Clean"
    return "Balanced"


def table_1(figures: Dict[str, Any]) -> str:
    rows_by_id = {r["locus_id"]: r for r in read_csv("head_to_head.csv")}
    loci = {l["id"]: l for l in json.loads(PROVENANCE.read_text(encoding="utf-8"))["loci"]}
    rows, record = [], {}
    for locus_id, organism, gene in HEADLINE:
        r, meta = rows_by_id[locus_id], loci[locus_id]
        screened = int(r["candidates_screened"])
        rejected = screened - int(r["candidates_passing_qc"])
        rows.append([organism, gene, esc(meta["accession_retrieved"]),
                     f"{rejected} ({float(r['qc_rejection_rate_pct']):.1f}\\%)",
                     r["quality_score"], qc_comment(r),
                     f"{float(r['primer3_time_ms']):.1f}", f"{float(r['rerank_time_ms']):.1f}"])
        record[locus_id] = {"screened": screened, "rejected": rejected,
                            "score": int(r["quality_score"])}
    figures["table_1"] = record
    return table(
        "tab:targets",
        "Candidate selection and secondary-structure quality control across five "
        "diagnostic targets. Sequences were retrieved from the listed RefSeq "
        "records and verified against them before use.",
        "lllrrlrr",
        ["Target", "Gene / region", "Accession", "Rejected", "Score",
         "Thermo. QC", "Primer3 (ms)", "Re-rank (ms)"],
        rows,
        note="All five windows are 300~bp and 30 candidate pairs were screened for "
             "each. Thermo. QC summarises the outcome: Clean, no pair rejected; "
             "Balanced, some rejected with no marginal duplex retained; Dimer risk, "
             "at least a quarter rejected. Rejected counts pairs failing the "
             "absolute hairpin, dimer "
             "or 3$'$ stability limits. Score is the composite quality score "
             "(0--100) of the selected pair. Times are wall-clock on one CPU thread.",
        star=True,
        size="footnotesize",
    )


def table_2(figures: Dict[str, Any]) -> str:
    rows_by_id = {r["locus_id"]: r for r in read_csv("raa_probes.csv")}
    rows, record = [], {}
    for locus_id, organism, _ in HEADLINE:
        r = rows_by_id[locus_id]
        if r["probe_designed"] == "True":
            cells = [r["probe_length_nt"], r["probe_tm_c"], r["probe_gc_pct"],
                     r["thf_index_5prime"],
                     "Yes" if r["twistamp_compliant"] == "True" else "No"]
            designed = "Yes"
        else:
            cells = ["---"] * 4 + ["No"]
            designed = "No"
        rows.append([organism, *cells, f"{float(r['runtime_ms']):.1f}"])
        record[locus_id] = designed
    figures["table_2"] = record
    return table(
        "tab:raa",
        "Automated exo-probe placement for the same five targets under the "
        "TwistAmp spatial rules.",
        "lrrrrlr",
        ["Target", "Length (nt)", "$T_\\mathrm{m}$ ($^\\circ$C)", "GC (\\%)",
         "Abasic site (nt)", "Compliant", "Time (ms)"],
        rows,
        note="A probe was designed for all five targets and none needed a "
             "substituted base at a label position. Abasic site is its position "
             "from the 5$'$ end; a probe needing a substitution would be reported "
             "as non-compliant.",
        star=True,
    )


def table_3(figures: Dict[str, Any]) -> str:
    rows = []
    for name, label in (("raa_probes.csv", "Curated ($n = 36$)"),
                        ("raa_probes_expanded.csv", "Expanded ($n = 150$)")):
        data = read_csv(name)
        designed = [r for r in data if r["probe_designed"] == "True"]
        compliant = [r for r in designed if r["twistamp_compliant"] == "True"]
        thf = [int(r["thf_index_5prime"]) for r in designed]
        tm = [float(r["probe_tm_c"]) for r in designed]
        runtime = [float(r["runtime_ms"]) for r in data]
        rows.append([label, len(data),
                     f"{len(designed)} ({100 * len(designed) / len(data):.1f}\\%)",
                     f"{len(compliant)} ({100 * len(compliant) / len(data):.1f}\\%)",
                     len(designed) - len([r for r in designed if r["label_mismatches"] == "0"]),
                     f"{min(thf)}--{max(thf)}",
                     f"{statistics.median(tm):.1f}",
                     f"{statistics.median(runtime):.1f}"])
        figures.setdefault("placement", {})[label] = {
            "loci": len(data), "designed": len(designed), "compliant": len(compliant)}
    return table(
        "tab:placement",
        "Exo-probe placement across the full benchmark sets.",
        "lrrrrrrr",
        ["Locus set", "Loci", "Designed", "Compliant", "Subst.",
         "Abasic site (nt)", "Med. $T_\\mathrm{m}$", "Med. (ms)"],
        rows,
        star=True,
    )


def table_4(figures: Dict[str, Any]) -> str:
    comparison = read_json("primedrpa_comparison.json")
    if not comparison:
        return ""
    reports = comparison["reports"]
    probes = sum(r["distinct_probes"] for r in reports)
    any_ok = sum(r["with_any_compliant_placement"] for r in reports)
    none_ok = sum(r["with_no_compliant_placement"] for r in reports)
    first_ok = sum(r["first_site_compliant"] for r in reports)
    zero = sum(1 for r in reports if r["first_site_compliant"] == 0)
    figures["primedrpa"] = {"loci": len(reports), "probes": probes,
                            "none": none_ok, "first": first_ok, "zero_loci": zero}
    rows = [
        ["Loci returning primer/probe sets", f"{len(reports)} of 36"],
        ["Primer/probe sets returned", sum(r["probe_sets_returned"] for r in reports)],
        ["Distinct probe sequences", probes],
        ["Admitting a compliant placement", f"{any_ok} ({100 * any_ok / probes:.1f}\\%)"],
        ["Admitting no compliant placement", f"{none_ok} ({100 * none_ok / probes:.1f}\\%)"],
        ["Compliant at the site its own rule identifies",
         f"{first_ok} ({100 * first_ok / probes:.1f}\\%)"],
        ["Loci with no probe compliant at that site", f"{zero} of {len(reports)}"],
    ]
    return table(
        "tab:primedrpa",
        "Label placement left unresolved on the probes returned by PrimedRPA.",
        "lr",
        ["Measure", "Value"],
        rows,
        note="PrimedRPA screens probes for labelability and exports raw sequences; "
             "placement is left to the user. These figures measure that open "
             "problem, not the quality of the probes it selects.",
    )


def table_5(figures: Dict[str, Any]) -> str:
    rows = []
    for length in range(46, 53):
        window = range(THF_MIN, length - MIN_DOWNSTREAM)
        counts = []
        for name in ("raa_probes.csv", "raa_probes_expanded.csv"):
            counts.append(sum(1 for r in read_csv(name)
                              if r["probe_designed"] == "True"
                              and int(r["probe_length_nt"]) == length))
        rows.append([length,
                     f"{window.start}" if len(window) == 1 else f"{window.start}--{window.stop - 1}",
                     len(window), *counts])
    figures["geometry"] = {L: len(range(THF_MIN, L - MIN_DOWNSTREAM)) for L in range(46, 53)}
    return table(
        "tab:geometry",
        "Admissible abasic-site positions by probe length, and the lengths the "
        "engine selected.",
        "rlrrr",
        ["Probe length (nt)", "Admissible positions", "Count",
         "Curated", "Expanded"],
        rows,
        note="A probe of length $L$ admits the abasic site only where "
             "$30 \\leq t \\leq L-16$.",
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    figures: Dict[str, Any] = {}
    for name, body in (("table_1.tex", table_1(figures)),
                       ("table_2.tex", table_2(figures)),
                       ("table_3.tex", table_3(figures)),
                       ("table_4.tex", table_4(figures)),
                       ("table_5.tex", table_5(figures))):
        if body:
            (args.out_dir / name).write_text(body, encoding="utf-8", newline="\n")
            print(f"wrote {name}")
    (args.out_dir / "figures.json").write_text(json.dumps(figures, indent=2),
                                               encoding="utf-8", newline="\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

# PrimerLab

PrimerLab is an open-source Python toolkit for designing and checking PCR,
qPCR and recombinase-aided amplification (RAA/RPA) primers and probes. It wraps
the Primer3 design engine in a reproducible workflow: one YAML file in, a
ranked and quality-checked primer set out, with every decision recorded in a
machine-readable result.

[![PyPI](https://img.shields.io/pypi/v/primerlab.svg)](https://pypi.org/project/primerlab/)
[![Python](https://img.shields.io/badge/python-3.10%E2%80%933.12-blue.svg)](https://www.python.org/downloads/)
[![Tests](https://github.com/CORE-Lab-Research/primerlab/actions/workflows/test.yml/badge.svg)](https://github.com/CORE-Lab-Research/primerlab/actions/workflows/test.yml)
[![License: GPL v2](https://img.shields.io/badge/license-GPLv2-blue.svg)](LICENSE)
[![Docker](https://img.shields.io/badge/container-ghcr.io-blue.svg)](https://github.com/CORE-Lab-Research/primerlab/pkgs/container/primerlab)
[![Docs](https://img.shields.io/badge/docs-Mintlify-0D9488.svg)](https://primerlab-genomic.mintlify.app/)

## Contents

- [What PrimerLab does](#what-primerlab-does)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Workflows and commands](#workflows-and-commands)
- [Python API](#python-api)
- [Configuration](#configuration)
- [Output](#output)
- [Methods](#methods)
- [Reproducing the benchmarks](#reproducing-the-benchmarks)
- [Development](#development)
- [Citing PrimerLab](#citing-primerlab)
- [Software and references](#software-and-references)
- [Acknowledgements](#acknowledgements)
- [License](#license)

## What PrimerLab does

PrimerLab takes a template sequence and a set of design constraints and returns
primer pairs (and probes, where the assay needs one) that have passed a common
set of quality checks. Around that core it adds the analyses a primer usually
needs before it is ordered:

- **Design**: conventional PCR, qPCR with a TaqMan-style hydrolysis probe or
  with SYBR Green, nested and semi-nested PCR, and RAA/RPA primer sets with an
  exo-probe whose fluorophore, THF abasic site and quencher positions are placed
  automatically.
- **Quality control**: hairpin, self-dimer and cross-dimer free energy, 3'-end
  stability, GC content and clamp, homopolymer runs, Tm balance between primers,
  and amplicon length and GC.
- **Ranking**: candidates that pass QC are ordered by a composite quality score
  rather than by Primer3's penalty alone (configurable; see [Methods](#methods)).
- **Specificity**: off-target search with BLAST+ against a FASTA file or an
  existing BLAST database, in-silico PCR against a template, and cross-species
  checks. A search that cannot run is reported as failed, never as specific.
- **qPCR tools**: probe binding simulation, SYBR melt-curve prediction, amplicon
  QC and amplification-efficiency estimates from a standard curve.
- **Reporting**: JSON result files for pipelines, Markdown/HTML reports,
  PDF reports through the Python API, CSV primer tables and an IDT ordering sheet.

## Installation

PrimerLab needs Python 3.10 or newer. It is tested on Linux and macOS with
Python 3.10, 3.11 and 3.12. On Windows, use WSL.

### From PyPI

```bash
pip install primerlab
```

The Python dependencies, including Primer3 (`primer3-py`) and the ViennaRNA
Python bindings, install automatically. Two features also call external
programs, which pip cannot install:

| Feature | Programs needed | How to get them |
|---------|-----------------|-----------------|
| Off-target search, species check | `blastn`, `makeblastdb` (NCBI BLAST+) | `conda install -c bioconda blast` or `sudo apt install ncbi-blast+` |
| Secondary-structure checks that call ViennaRNA directly | `RNAfold`, `RNAcofold` | `conda install -c bioconda viennarna` or `sudo apt install vienna-rna` |

PrimerLab runs without them; the features that need them report that the tool
is missing instead of producing a result.

### With conda

[`environment.yml`](environment.yml) installs PrimerLab together with BLAST+
and ViennaRNA from Bioconda:

```bash
conda env create -f environment.yml
conda activate primerlab
```

### With Docker

```bash
docker pull ghcr.io/core-lab-research/primerlab:1.3.1
docker run --rm -v "$(pwd)":/data ghcr.io/core-lab-research/primerlab:1.3.1 \
    run pcr --config /data/config.yaml --out /data/results
```

The image includes BLAST+ and ViennaRNA.

### As a snap

```bash
sudo snap install primerlab
```

The snap (amd64) bundles BLAST+ and ViennaRNA and runs under strict
confinement. To build it yourself, run `snapcraft pack` with the recipe in
[`snap/`](snap/snapcraft.yaml).

### From source

```bash
git clone https://github.com/CORE-Lab-Research/primerlab.git
cd primerlab
pip install -e ".[dev]"
```

### Checking the installation

```bash
primerlab --version
primerlab health      # lists optional tools that were found or are missing
```

The package was called `primerlab-genomic` before version 1.3.0. That name
still installs `primerlab`, but new installs should use the new name.

## Quick start

Write a starting configuration, put your template sequence in it, and run it:

```bash
primerlab init --workflow pcr --output my_assay.yaml
# edit my_assay.yaml: set input.sequence or input.sequence_path
primerlab run pcr --config my_assay.yaml --out results/
```

Ready-made configurations are in [`examples/`](examples/):

```bash
primerlab run pcr  --config examples/pcr_standard.yaml
primerlab run qpcr --config examples/qpcr_taqman.yaml
primerlab run qpcr --config examples/qpcr_sybr.yaml
```

Add an off-target check against a FASTA file or BLAST database in the same run:

```bash
primerlab run pcr --config my_assay.yaml --blast --blast-db genome.fasta
```

A FASTA file is indexed with `makeblastdb` on first use and the index is cached
under `~/.primerlab/blastdb/`.

## Workflows and commands

### Design workflows

| Command | Purpose |
|---------|---------|
| `primerlab run pcr` | Conventional PCR primer pairs |
| `primerlab run qpcr` | qPCR primers with a hydrolysis probe (`mode: taqman`, default) or without one (`mode: sybr`) |
| `primerlab raa` | RAA/RPA primers and exo-probe, with optional in-silico validation (`--validate`) |
| `primerlab nested-design`, `seminested-design` | Outer and inner primer pairs for nested and semi-nested PCR |
| `primerlab check-primers` | Evaluate existing primers against a template without designing new ones |
| `primerlab design-probe` | Design a probe for an existing primer pair |
| `primerlab batch-generate`, `batch-run` | Generate configurations from a CSV and run them in batch |

Useful options for `run`: `--blast/--blast-db` (off-target check),
`--validate` (in-silico PCR), `--check-compat` (multiplex compatibility),
`--report --report-format markdown|html|json`, `--export idt,sigma,thermo`,
`--mask auto|lowercase|n|none` (exclude soft-masked or N regions) and
`--dry-run`.

### Analysis commands

| Command | Purpose |
|---------|---------|
| `blast` | Off-target search for a set of primers |
| `insilico` | In-silico PCR of primers against a template (linear or `--circular`) |
| `species-check` | Cross-reactivity against off-target species sequences |
| `check-compat` | Compatibility of several primer pairs in one multiplex reaction |
| `dimer-matrix` | Pairwise dimer free-energy matrix for a primer set |
| `tm-gradient` | Predicted performance across an annealing-temperature gradient |
| `probe-check` | Probe binding simulation across temperatures |
| `melt-curve` | Predicted SYBR Green melt curve of an amplicon |
| `amplicon-qc` | Length, GC and structure checks for a qPCR amplicon |
| `qpcr-efficiency` | Efficiency from a standard curve, or predicted from primer properties |
| `stats` | Sequence statistics before design |
| `compare`, `compare-batch` | Compare two or more design results |
| `coverage-map`, `plot` | Amplicon coverage map and other figures |
| `validate`, `preset`, `history`, `health` | Configuration validation, parameter presets, run history, environment check |

`primerlab <command> --help` lists every option. The full reference is in
[docs/reference/cli.md](docs/reference/cli.md).

Some examples:

```bash
# In-silico PCR
primerlab insilico --primers examples/insilico/primers.json \
                   --template examples/insilico/template.fasta

# Off-target search of existing primers
primerlab blast --primers primers.json --database genome.fasta

# Can these primer pairs share one tube?
primerlab check-compat --primers primer_set.json

# Nested PCR
primerlab nested-design --sequence template.fasta \
    --outer-min 400 --outer-max 600 --inner-min 150 --inner-max 250
```

## Python API

```python
from primerlab.api import design_pcr_primers, design_qpcr_assays

sequence = open("template.txt").read().strip()

result = design_pcr_primers(sequence)
print(result.primers["forward"].sequence)
print(result.primers["reverse"].sequence)
print(result.amplicons[0].length)

qpcr = design_qpcr_assays(sequence, {
    "parameters": {
        "product_size_range": [[70, 200]],
        "probe": {"tm": {"min": 68.0, "opt": 70.0, "max": 72.0}},
    }
})
print(qpcr.primers["probe"].sequence, qpcr.efficiency)
```

`primerlab.api` also provides `design_raa_assays`, `check_offtargets`,
`validate_primers`, `check_primer_compatibility`, `analyze_amplicon`,
`predict_melt_curve_api` and others; see the
[API reference](docs/reference/api/index.md).

## Configuration

A workflow is described by one YAML file. A minimal PCR configuration:

```yaml
workflow: pcr

input:
  sequence_path: template.fasta     # or: sequence: "ATGC..."

parameters:
  product_size: {min: 200, opt: 400, max: 600}
  primer_size: {min: 18, opt: 20, max: 24}
  tm: {min: 58.0, opt: 60.0, max: 62.0}

output:
  directory: results
```

A TaqMan qPCR assay adds a probe block:

```yaml
workflow: qpcr

input:
  sequence_path: template.fasta

parameters:
  product_size: {min: 70, opt: 100, max: 150}
  primer_size: {min: 18, opt: 20, max: 24}
  tm: {min: 58.0, opt: 60.0, max: 62.0}
  probe:
    size: {min: 18, opt: 24, max: 30}
    tm: {min: 68.0, opt: 70.0, max: 72.0}
```

Set `mode: sybr` at the top level to design without a probe. Thermodynamic
settings (Tm method, salt correction, cation and oligo concentrations), most
Primer3 options, QC thresholds and the ranking mode are also set here. Every key
is documented in [docs/reference/config.md](docs/reference/config.md), and
`primerlab preset` lists ready-made parameter sets.

## Output

Each run writes a timestamped directory inside the output directory, for
example `results/20261220_211031_PCR/`, containing:

| File | Contents |
|------|----------|
| `result.json` | Primers, probe, amplicon, QC results, scores, off-target results and the settings used |
| `report.md` | Human-readable report |
| `primers.csv` | Primer table |
| `order_idt.csv` | Ordering sheet in IDT bulk format |
| `enhanced_report.md` | Extended report, written when `--report` is given |

PCR runs also keep an `audit.json` log in the output directory itself.

## Methods

**Primer and probe design.** Candidates are generated by Primer3 through
`primer3-py`. PrimerLab exposes Primer3's thermodynamic settings in the
configuration: melting temperature by nearest-neighbour parameters (SantaLucia,
1998) or by Breslauer et al. (1986), with salt correction after SantaLucia
(1998), Owczarzy et al. (2004, 2008) or Schildkraut and Lifson (1965).

**Quality control and scoring.** Each candidate is checked for hairpin,
self-dimer and cross-dimer free energy and 3'-end stability with Primer3's
thermodynamic analysis, and for GC content, GC clamp and homopolymer runs. These
results are combined with the Primer3 penalty into a 0–100 quality score. The
thresholds follow SantaLucia (1998), SantaLucia and Hicks (2004), Owczarzy et al.
(2004), Untergasser et al. (2012) and Rychlik and Rhoads (1989). Secondary
structure of primers and amplicons can also be evaluated with ViennaRNA (Lorenz
et al., 2011), using its DNA energy parameters (Mathews et al., 2004).

**Ranking.** Candidates that pass QC are ordered by the composite quality score,
with the Primer3 penalty as tie-breaker. Setting `qc.ranking_mode: penalty`
restores Primer3's own order.

**Probe binding.** Probe–target duplex stability, including mismatches, uses the
nearest-neighbour parameters of SantaLucia (1998) and Allawi and SantaLucia
(1997).

**Specificity.** Off-target sites are found with `blastn` from BLAST+ (Camacho
et al., 2009) and scored on the off-target binding sites found, mismatches
near the primer 3' end, and products that could form.
If a search fails, the result is marked as failed and graded `N/A`.

**RAA/RPA exo-probes.** Exo-probes (46–52 nt by default) are placed according to
the TwistAmp Assay Design Manual (TwistDx, 2022): the THF abasic site has at
least 30 probe bases on its 5' side (30–38 by default) and at least 15 on its
3' side, and the dT-fluorophore and dT-quencher sit within 0–2 nt on either
side of it. Probe Tm
under isothermal, high-magnesium conditions uses the magnesium correction of
Owczarzy et al. (2008). The design rules draw on Piepenburg et al. (2006), Euler
et al. (2013) and Abd El Wahed et al. (2015). Unlike PrimedRPA (Higgins et al.,
2019), which reports whether a probe could be labelled, PrimerLab outputs the
labelled sequence or states that no compliant placement exists.

Literature references are listed under [Software and references](#software-and-references).

## Reproducing the benchmarks

The benchmarks behind the manuscript are rebuilt from public NCBI records. Every
sequence is fetched, checked against its source record and stored with its
provenance:

```bash
export NCBI_EMAIL="you@institution.edu"
python benchmarks/fetch_reference_loci.py   # retrieve loci and provenance
python benchmarks/validate_loci.py          # quality gate; must pass first
python benchmarks/run_head_to_head.py
python benchmarks/run_raa_probes.py
python benchmarks/run_throughput.py
```

Results (CSV and JSON) are written to `benchmarks/results/`. See
[benchmarks/README.md](benchmarks/README.md) for the locus set and the contents
of each file.

## Development

```bash
pip install -e ".[dev]"
pytest
```

The test suite has about 1,500 tests and runs on every push and pull request,
on Ubuntu and macOS with Python 3.10–3.12. Project layout:

```text
primerlab/
├── api/          public Python API
├── cli/          command-line interface
├── config/       default configurations and presets
├── core/         shared logic: QC, scoring, off-target, in-silico PCR, qPCR,
│                 genotyping, reports, visualisation, tool wrappers
└── workflows/    pcr, qpcr and raa workflows
benchmarks/       reproducible manuscript benchmarks
docs/             user documentation (published with Mintlify)
examples/         example configurations and input files
snap/             snap packaging
tests/            test suite
```

Contribution guidelines are in [CONTRIBUTING.md](CONTRIBUTING.md), the
architecture is described in [STRUCTURE.md](STRUCTURE.md), and changes are
listed in [CHANGELOG.md](CHANGELOG.md). Bugs and feature requests go to the
[issue tracker](https://github.com/CORE-Lab-Research/primerlab/issues).

## Citing PrimerLab

If you use PrimerLab in your work, please cite the software, and also the
tools it builds on (below), in particular Primer3:

> Nandatama, E. (2026). *PrimerLab: A modular bioinformatics framework for
> automated primer and probe design* (Version 1.3.1) [Computer software].
> https://github.com/CORE-Lab-Research/primerlab

Citation metadata is in [CITATION.cff](CITATION.cff); GitHub's "Cite this
repository" button exports it as APA or BibTeX.

## Software and references

### Software PrimerLab depends on

| Software | Used for | Reference |
|----------|----------|-----------|
| [Primer3](https://github.com/primer3-org/primer3) | Primer and probe design, thermodynamic analysis | Untergasser et al. (2012); Koressaar and Remm (2007) |
| [primer3-py](https://github.com/libnano/primer3-py) | Python bindings to Primer3 | — |
| [ViennaRNA Package](https://www.tbi.univie.ac.at/RNA/) | Secondary-structure prediction (RNAfold, RNAcofold) | Lorenz et al. (2011) |
| [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/doc/blast-help/) | Off-target and species-specificity searches | Camacho et al. (2009) |
| [Biopython](https://biopython.org/) | Alignment fallback; NCBI retrieval and sequence parsing in the benchmarks | Cock et al. (2009) |
| [Matplotlib](https://matplotlib.org/) | Plots and figures | Hunter (2007) |
| [Jinja](https://jinja.palletsprojects.com/), [xhtml2pdf](https://github.com/xhtml2pdf/xhtml2pdf) | HTML and PDF reports | — |
| [PyYAML](https://pyyaml.org/), [Rich](https://github.com/Textualize/rich), [tqdm](https://github.com/tqdm/tqdm), [openpyxl](https://openpyxl.readthedocs.io/) | Configuration, terminal output, progress bars, Excel export | — |

### Literature

- Abd El Wahed, A., Patel, P., Faye, O., et al. (2015). Recombinase polymerase
  amplification assay for rapid diagnostics of dengue infection. *PLoS ONE*,
  10(6), e0129682. https://doi.org/10.1371/journal.pone.0129682
- Allawi, H. T., & SantaLucia, J., Jr. (1997). Thermodynamics and NMR of
  internal G·T mismatches in DNA. *Biochemistry*, 36(34), 10581–10594.
  https://doi.org/10.1021/bi962590c
- Breslauer, K. J., Frank, R., Blöcker, H., & Marky, L. A. (1986). Predicting
  DNA duplex stability from the base sequence. *PNAS*, 83(11), 3746–3750.
  https://doi.org/10.1073/pnas.83.11.3746
- Camacho, C., Coulouris, G., Avagyan, V., et al. (2009). BLAST+: architecture
  and applications. *BMC Bioinformatics*, 10, 421.
  https://doi.org/10.1186/1471-2105-10-421
- Cock, P. J. A., Antao, T., Chang, J. T., et al. (2009). Biopython: freely
  available Python tools for computational molecular biology and
  bioinformatics. *Bioinformatics*, 25(11), 1422–1423.
  https://doi.org/10.1093/bioinformatics/btp163
- Euler, M., Wang, Y., Heidenreich, D., et al. (2013). Development of a panel of
  recombinase polymerase amplification assays for detection of biothreat
  agents. *Journal of Clinical Microbiology*, 51(4), 1110–1117.
  https://doi.org/10.1128/JCM.02704-12
- Higgins, M., Ravenhall, M., Ward, D., et al. (2019). PrimedRPA: primer design
  for recombinase polymerase amplification assays. *Bioinformatics*, 35(4),
  682–684. https://doi.org/10.1093/bioinformatics/bty701
- Hunter, J. D. (2007). Matplotlib: a 2D graphics environment. *Computing in
  Science & Engineering*, 9(3), 90–95. https://doi.org/10.1109/MCSE.2007.55
- Koressaar, T., & Remm, M. (2007). Enhancements and modifications of primer
  design program Primer3. *Bioinformatics*, 23(10), 1289–1291.
  https://doi.org/10.1093/bioinformatics/btm091
- Lorenz, R., Bernhart, S. H., Höner zu Siederdissen, C., et al. (2011).
  ViennaRNA Package 2.0. *Algorithms for Molecular Biology*, 6, 26.
  https://doi.org/10.1186/1748-7188-6-26
- Mathews, D. H., Disney, M. D., Childs, J. L., et al. (2004). Incorporating
  chemical modification constraints into a dynamic programming algorithm for
  prediction of RNA secondary structure. *PNAS*, 101(19), 7287–7292.
  https://doi.org/10.1073/pnas.0401799101
- Owczarzy, R., You, Y., Moreira, B. G., et al. (2004). Effects of sodium ions on
  DNA duplex oligomers: improved predictions of melting temperatures.
  *Biochemistry*, 43(12), 3537–3554. https://doi.org/10.1021/bi034621r
- Owczarzy, R., Moreira, B. G., You, Y., Behlke, M. A., & Walder, J. A. (2008).
  Predicting stability of DNA duplexes in solutions containing magnesium and
  monovalent cations. *Biochemistry*, 47(19), 5336–5353.
  https://doi.org/10.1021/bi702363u
- Piepenburg, O., Williams, C. H., Stemple, D. L., & Armes, N. A. (2006). DNA
  detection using recombination proteins. *PLoS Biology*, 4(7), e204.
  https://doi.org/10.1371/journal.pbio.0040204
- Rychlik, W., & Rhoads, R. E. (1989). A computer program for choosing optimal
  oligonucleotides for filter hybridization, sequencing and in vitro
  amplification of DNA. *Nucleic Acids Research*, 17(21), 8543–8551.
  https://doi.org/10.1093/nar/17.21.8543
- SantaLucia, J., Jr. (1998). A unified view of polymer, dumbbell, and
  oligonucleotide DNA nearest-neighbor thermodynamics. *PNAS*, 95(4),
  1460–1465. https://doi.org/10.1073/pnas.95.4.1460
- SantaLucia, J., Jr., & Hicks, D. (2004). The thermodynamics of DNA structural
  motifs. *Annual Review of Biophysics and Biomolecular Structure*, 33,
  415–440. https://doi.org/10.1146/annurev.biophys.32.110601.141800
- Schildkraut, C., & Lifson, S. (1965). Dependence of the melting temperature of
  DNA on salt concentration. *Biopolymers*, 3(2), 195–208.
  https://doi.org/10.1002/bip.360030207
- TwistDx Ltd. (2022). *TwistAmp Assay Design Manual*.
- Untergasser, A., Cutcutache, I., Koressaar, T., et al. (2012). Primer3—new
  capabilities and interfaces. *Nucleic Acids Research*, 40(15), e115.
  https://doi.org/10.1093/nar/gks596

## Acknowledgements

PrimerLab stands on the work of the developers and maintainers of Primer3,
primer3-py, the ViennaRNA Package, NCBI BLAST+ and Biopython, and of the
scientific Python libraries listed above. The benchmark loci come from NCBI's
public sequence databases, retrieved through NCBI's E-utilities. The exo-probe
comparison uses PrimedRPA, released by Higgins et al. (2019).

## License

PrimerLab is distributed under the
[GNU General Public License v2.0](LICENSE). It links to `primer3-py`, which is
also licensed under GPL-2.0.

© 2025–present Engki Nandatama

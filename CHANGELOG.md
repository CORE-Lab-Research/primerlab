# Changelog

All notable changes to PrimerLab will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- ViennaRNA folds DNA with its DNA energy parameters (Mathews et al., 2004)
  instead of the RNA parameters. ΔG values from amplicon analysis, the
  compatibility and multiplex dimer checks, and RAA target accessibility are
  less negative than before, so fewer structures and dimers are flagged. PCR
  and qPCR primer selection uses Primer3 and does not change (#7).
- The RAA accessibility threshold is now -11 kcal/mol per 100 nt instead of
  -25, to match the DNA energy scale. On 32 benchmark loci it flags 32% of the
  top candidates, against 39% before, and rankings differ for some loci (#7).

### Fixed

- `cached_delta_g` always returned `None`.

## [1.3.1] - 2026-12-28

### Fixed

- `primerlab raa` without `--config` failed outside a source checkout, because
  the default config was looked up relative to the current directory (#12).
- qPCR probe hairpin ΔG was compared in cal/mol against a kcal/mol threshold,
  so probes with weak hairpins were flagged as too stable (#3).
- `primerlab dimer-matrix` had the same unit error: ΔG values were 1000 times
  too large, and ordinary primer sets were graded F.
- `offtarget.evalue`, `offtarget.identity` and `offtarget.max_hits` were
  ignored by the PCR workflow, and the E-value never reached `blastn` (#4).
- The RAA summary printed a Primer3 penalty of 0.000 for every candidate and
  called the penalty a score. It now shows the ranking score and the penalty,
  and `summary.json` has both as `final_score` and `p3_penalty` (#13).
- The update check compared versions as text, so 1.10 looked older than 1.9,
  and suggested installing from git instead of PyPI (#5).
- The Docker and Singularity images lacked `RNAfold` and `RNAcofold` (#6).

### Changed

- The license metadata uses the SPDX expression `GPL-2.0-only`; building from
  source needs setuptools 77 or newer (#9).

### Removed

- `primerlab run crispr`, which was listed but never implemented (#8).

## [1.3.0] - 2026-12-20

### Changed

- **Renamed to PrimerLab.** The PyPI package is now `primerlab`
  (`pip install primerlab`), matching the import name and the CLI command.
  The repository moved to https://github.com/CORE-Lab-Research/primerlab
  (old URLs redirect) and the container image to
  `ghcr.io/core-lab-research/primerlab`.
- **Candidate ranking now follows the quality score.** QC-passing candidates
  are ordered by PrimerLab's composite quality score, with Primer3's penalty
  only breaking ties. The same config can select a different primer pair than
  1.2. Set `qc.ranking_mode: penalty` to restore the previous order.

### Added

- `qc.ranking_mode` config option (`quality` or `penalty`).
- Reproducible manuscript benchmarks in `benchmarks/`, built from NCBI records
  with recorded provenance and a validation gate.
- Snap package (`snap/snapcraft.yaml`, core24, strict confinement) bundling
  BLAST+ and ViennaRNA.
- `primerlab-genomic` on PyPI is now a transitional package that installs
  `primerlab`, so existing `pip install primerlab-genomic` commands keep working.

### Fixed

- **A failed off-target search no longer reports perfect specificity.** When
  `blastn` could not run, the off-target check returned a score of 100 and
  grade A. It now marks the search as failed, grades it `N/A`, flags the pair
  as not specific, and `primerlab blast` exits with status 1.
- FASTA files passed as a BLAST database are indexed with `makeblastdb`
  automatically and cached under `~/.primerlab/blastdb/`. Previously they were
  handed to `blastn` unindexed and every search failed.
- `primerlab run --blast --blast-db <db>` now runs the off-target check; the
  flags were accepted but ignored. The result is written to `result.json`.
- PDF reports work from an installed package: the report templates are now
  included in the wheel, and the declared PDF dependency is `xhtml2pdf`, the
  library the code actually uses, instead of WeasyPrint.
- Output from `primerlab blast` is no longer lost when stdout is a pipe.

## [1.1.0] - 2026-04-27 - Thermodynamic Engine & Advanced Primer3 Features

### Highlights

**Major feature release completing the Thermodynamic Engine initiative (Phases 1–4)**

- Full Primer3 configuration coverage — 40+ new YAML parameters exposed
- Advanced PRIMER_TASK variants: `check_primers`, `pick_sequencing_primers`, `pick_discriminative_primers`
- Restriction site (cloning) overhang addition with 24 built-in enzymes
- IUPAC template preservation and degenerate primer analysis
- Multi-library mispriming/mishybridization support
- Windows multiprocessing stability fix (pickle-safe worker functions)

### Added

**Phase 1 — Configuration Expansion**
- Config `thermodynamics.*`: `tm_method`, `salt_corrections`, `salt_monovalent`, `salt_divalent`, `dntp_conc`, `dna_conc`
- Config `parameters.max_poly_x`, `parameters.max_ns` exposed via YAML and CLI
- CLI `--max-poly-x`, `--max-ns`, `--num-candidates` flags for `run` command
- Config `parameters.gc.opt`, `gc.min`, `gc.max` → `PRIMER_OPT_GC_PERCENT`
- Config `parameters.included_region`, `parameters.excluded_regions`
- Config `parameters.force_left_start/end`, `parameters.force_right_start/end`
- Config `parameters.must_match_five_prime`, `parameters.must_match_three_prime`
- Config `parameters.qc_method` (`threshold` vs `any`) for self-complementarity checks
- Config `parameters.weights.*` → `PRIMER_WT_*` penalty weights
- 8 new tests in `tests/test_config_thermo.py`

**Phase 2 — Re-ranking & ViennaRNA Integration**
- Re-ranking pipeline: `RerankingEngine` with pluggable scoring functions
- Pre-Primer3 filtering and post-design ranking integrated in workflow
- ViennaRNA amplicon structure evaluation (optional dependency)
- `SEQUENCE_INTERNAL_OLIGO_EXCLUDED_REGION` support for probe exclusions

**Phase 3 — Workflow Orchestration**
- `QCResult.end_stability_ok`, `QCResult.end_stability_dg` fields
- Semi-nested PCR workflow (`primerlab run seminested`)
- Genotyping/variant-aware primer design improvements

**Phase 4 — New Primer3 Features**
- `SequenceLoader.load()` now accepts `preserve_iupac` (default: `True`) and `input_type` (`auto|dna|rna`) parameters
- CLI `--input-type dna|rna|auto` for the `run` command
- `Primer.degeneracy_multiplier` and `Primer.possible_sequences` auto-calculated from IUPAC codes
- Automatic warning when primer degeneracy > 256
- New CLI subcommand: `check-primers --forward SEQ --reverse SEQ --template FILE`
- New CLI subcommand: `design-probe --primers FILE --template FILE`
- CLI `--pick-only left|right` for single-sided primer design
- Config `parameters.mispriming_library` → `PRIMER_MISPRIMING_LIBRARY` with path validation
- Config `parameters.repeat_library` → `PRIMER_INTERNAL_MIPO_LIBRARY` with path validation
- Config `parameters.probe.mishyb_library_path` → `PRIMER_INTERNAL_MISHYB_LIBRARY`
- `workflow: sequencing` → Primer3 `pick_sequencing_primers` TASK
- Config `parameters.sequencing_lead`, `sequencing_spacing`, `sequencing_accuracy`
- `workflow: discriminative` → Primer3 `pick_discriminative_primers` TASK
- CLI `--add-sites EcoRI,BamHI` with 24 built-in restriction enzyme sequences
- `Primer3Wrapper._apply_restriction_overhangs()` — prepends recognition site + GC clamp to 5' ends
- Right primer gets reverse-complement of recognition site for correct sense-strand appearance post-PCR
- New tests: `test_p3_wrapper_pick_only.py`, `test_p3_wrapper_tasks.py`, `test_primer_degeneracy.py`, `test_p3_wrapper_libraries.py`

### Fixed

- **Critical**: `UnboundLocalError: cannot access local variable 'load_and_merge_config'` — local imports inside `main()` were shadowing the module-level import, causing all `run` and `compat-check` commands to crash
- Windows multiprocessing `pickle` error: moved `_run_p3_process` worker to module-level (top-level function)
- Unicode `❌` characters removed from terminal print statements to prevent `UnicodeEncodeError` on Windows cp1252
- `test_export.py` fixtures updated with missing `QCResult.end_stability_ok` / `end_stability_dg` fields
- Subprocess tests fixed to use `sys.executable` instead of hardcoded `python`

### Changed

- Version: `1.0.1` → `1.1.0`
- Default `input.preserve_iupac` is now `True` (IUPAC codes kept in template sequences)
- `Primer3Wrapper` imports moved to top-level of `cli/main.py` for correct Python scoping

---

## [1.0.0] - 2026-01-11 - Stable Release 🎉

### Highlights

**First production-ready release of PrimerLab!**

- 1286+ passing tests with 76% code coverage
- Full PCR, qPCR, Nested PCR, and In-silico workflows
- Docker, Conda, and Pip installation options
- Comprehensive API documentation

### Added

- **Production Status**: Changed from Beta to Production/Stable
- **Documentation**: Complete tutorials, API reference, configuration guide
- **Report Standardization**: Unified report format across all workflows

### Changed

- Version bump from 0.9.x to 1.0.0
- Updated all badges and documentation to reflect stable release

### Installation

```bash
# PyPI (recommended)
pip install primerlab-genomic

# Docker
docker pull ghcr.io/engkinandatama/primerlab-genomic:1.0.0

# Conda
conda env create -f environment.yml
```

---

## [0.9.0] - 2026-01-11 - Docker Foundation

### Added

- **Docker Support**
  - Multi-stage `Dockerfile` with Primer3, ViennaRNA, BLAST+
  - `.dockerignore` for optimized builds
  - GitHub Actions `docker.yml` for auto-build on tag push
  - Image published to GitHub Container Registry (GHCR)

### Documentation

- Installation options: Docker, Conda, Pip

### Usage

```bash
# Pull and run
docker pull ghcr.io/engkinandatama/primerlab-genomic:latest
docker run primerlab-genomic --version

# Run with local config
docker run -v $(pwd):/data primerlab-genomic run pcr --config /data/config.yaml
```

---

## [0.8.3] - 2026-01-11 - Performance Optimization

### Added

- **LRU Caching Module** (`core/cache.py`)
  - `cached_calc_tm()` - Cache Tm calculations (10k entries)
  - `cached_gc_content()` - Cache GC% calculations
  - `cached_delta_g()` - Cache ViennaRNA ΔG calculations
  - `get_cache_stats()` - Monitor cache performance
  - `clear_caches()` - Clear all caches

### Tests

- Created `test_cache.py` with 12 test cases for caching
- All 1286 tests passing (+13 new)

### Performance

- Expected 2-5x speedup for repeated Tm calculations
- ~1-2MB memory for 10k cached sequences

---

## [0.8.2] - 2026-01-09 - Architecture Polish

### Added

- **Model Serialization**
  - Added `to_dict()` methods to 10 dataclasses for consistent JSON export
  - Files updated: offtarget/finder.py, insilico/binding.py, insilico/engine.py, config_validator.py, reranking.py
  - Created `test_model_serialization.py` with 10 tests for serialization

### Changed

- **Dataclass Standardization**
  - `OfftargetHit`, `OfftargetResult`, `PrimerPairOfftargetResult` now have `to_dict()`
  - `BindingSite`, `PrimerBinding`, `AmpliconPrediction`, `InsilicoPCRResult` now have `to_dict()`
  - `ValidationError`, `ValidationResult`, `CandidateScore` now have `to_dict()`

### Tests

- All 1273 tests passing (1263 + 10 new serialization tests)
- 6 mock tests skipped (require Primer3 installation)

---

## [0.8.0] - 2026-01-04 - Code Quality Foundation

### Added

- **Type Checking Infrastructure**
  - Created `mypy.ini` configuration for gradual typing adoption
  - Added `py.typed` marker for PEP 561 compliance
  - Fixed 7 type errors in core modules (exceptions, public, database, sequence)

- **Exception Testing**
  - Added 20 comprehensive unit tests for all exception classes
  - Full coverage for PrimerLabException, ConfigError, SequenceError, etc.

- **API Documentation**
  - Added `Example:` sections to 6 public API docstrings
  - Functions: validate_primers, design_pcr/qpcr, check_offtargets, analyze_amplicon

### Changed

- **Technical Debt Cleanup**
  - Refactored `visualization.py` → `core/visualization/gc_profile.py` (proper package structure)
  - Replaced bare `except:` handlers with specific exception types
  - Fixed missing `os` import in cli/main.py
  - Removed unnecessary `global` statements in logger.py

### Fixed

- **Flake8 Style Issues**
  - Fixed 5,162 W391 (trailing blank lines) errors
  - Fixed 3,526 W293 (blank whitespace) errors
  - Zero critical flake8 errors (E9, F63, F7, F82)

### Tests

- All 731 tests passing
- +20 exception tests

### Notes

- 206 mypy type errors deferred to pre-release (documented in mypy.ini)
- Backward compatible, no breaking API changes

---

## [0.7.4] - 2026-01-02

### Added

- **qPCR Efficiency Tools** (`core/qpcr/efficiency.py`)
  - Standard curve calculator from Ct values
  - Primer efficiency prediction based on thermodynamics
  - CLI: `primerlab qpcr-efficiency calculate/predict`

- **Advanced qPCR Features** (`core/qpcr/advanced.py`)
  - HRM (High Resolution Melt) design optimization
  - Internal control primer recommendations (GAPDH, ACTB, 18S)
  - Probe quencher recommendation (FAM/VIC + BHQ-1/MGB etc)
  - dPCR compatibility check

### Tests

- Added 27 new tests (11 efficiency + 16 advanced qPCR)
- Total tests: 711

---

## [0.7.3] - 2026-01-02

### Added

- **Config Templates** (3 new presets)
  - `diagnostic_pcr` - High-specificity for clinical diagnostics (80-200bp)
  - `sequencing_pcr` - Optimized for Sanger sequencing (400-1000bp)
  - `cloning_pcr` - For molecular cloning with restriction sites (200-3000bp)
  - All presets include metadata with recommended use cases

- **CLI Improvements**
  - `--dry-run` option for previewing configuration
  - `--verbose` option for detailed output during workflow

### Tests

- Added 14 new tests (7 preset + 7 CLI)

---

## [0.7.2] - 2026-01-02

### Added

- **Amplicon Coverage Map** (`core/visualization/coverage_map.py`)
  - Primer position overlay on sequence
  - Multi-primer coverage visualization
  - SVG export with interactive elements
  - CLI: `primerlab coverage-map`

- **Enhanced HTML Reports** (`core/report/html_enhanced.py`)
  - Interactive sortable tables
  - Modern responsive design with gradients
  - Metric cards for summary statistics
  - Report templating system

### Tests

- Added 19 new tests (10 coverage map + 9 HTML reports)

---

## [0.7.1] - 2026-01-02

### Added

- **Primer Dimer Matrix** (`core/analysis/dimer_matrix.py`)
  - NxN pairwise dimer analysis
  - SVG heatmap visualization with color-coded ΔG values
  - Problematic pair detection
  - CLI: `primerlab dimer-matrix`

- **Batch Comparison** (`core/analysis/batch_compare.py`)
  - Compare multiple design runs
  - Quality score analysis and ranking
  - Difference detection (Tm, size, quality variance)
  - Diff report generation (text, JSON, markdown)
  - CLI: `primerlab compare-batch`

### Tests

- Added 20 new tests (11 dimer matrix + 9 batch compare)

---

## [0.7.0] - 2026-01-02

### Added

- **Nested PCR Design** (`core/variants/nested.py`)
  - Outer primer pair design (larger amplicon)
  - Inner primer pair design (within outer amplicon)
  - Tm optimization between outer/inner pairs
  - Scoring system for nested set quality
  - CLI: `primerlab nested-design`

- **Semi-Nested PCR Design** (`core/variants/seminested.py`)
  - Shared primer detection (forward or reverse)
  - Unique inner primer design
  - Compatible with standard PCR workflows
  - CLI: `primerlab seminested-design`

- **PCR Variants Data Models** (`core/variants/models.py`)
  - `NestedPrimerSet` dataclass
  - `NestedPCRResult` dataclass

### Tests

- Added 18 new tests (11 nested + 7 seminested)

---

## [0.6.2] - 2026-01-01

### Added

- **CLI Tests** (`tests/test_cli_qpcr.py`)
  - Unit tests for `probe-check` command
  - Unit tests for `melt-curve` command
  - Unit tests for `amplicon-qc` command
  - Tests for `--plot-melt` option

### Changed

- **README.md**: Updated with v0.6.x feature highlights
- Total tests: 613+

---

## [0.6.1] - 2026-01-01

### Added

- **CLI Documentation** (`docs/cli/`)
  - `probe-check.md` - Probe binding check docs
  - `melt-curve.md` - Melt curve prediction docs
  - `amplicon-qc.md` - Amplicon QC docs
  - Updated README index

- **API Documentation** (`docs/api/public.md`)
  - `score_genotyping_primer_api()` documentation
  - `validate_rtpcr_primers_api()` documentation

- **CLI Options**
  - `--plot-melt` option for run command
  - `--plot-format` option (svg/png)

---

## [0.6.0] - 2026-01-01

### Added

- **Allele Discrimination / Genotyping** (`core/genotyping/`)
  - Allele-specific primer scoring engine
  - SNP position validation (3' end critical)
  - Discrimination Tm calculator
  - `score_genotyping_primer_api()` function

- **RT-qPCR Enhancements** (`core/rtpcr/`)
  - Exon junction detection for RT-specificity
  - gDNA contamination risk assessment
  - Transcript annotation loader (GTF/BED)
  - `validate_rtpcr_primers_api()` function

- **Melt Curve Visualization** (`core/qpcr/melt_plot.py`)
  - SVG melt curve plot generation
  - PNG export with matplotlib
  - Multi-peak annotation

- **CLI qPCR Commands**
  - `primerlab probe-check` - TaqMan probe binding check
  - `primerlab melt-curve` - SYBR melt curve prediction
  - `primerlab amplicon-qc` - Amplicon quality validation

### Tests

- Added 38 new tests (15 genotyping + 14 rtpcr + 9 melt plot)
- Total tests: 604

---

## [0.5.0] - 2024-12-30

### Added

- **qPCR Probe Binding Simulation** (`core/qpcr/probe_binding.py`)
  - Nearest-neighbor thermodynamic Tm calculation for probes
  - Binding efficiency simulation across temperature range
  - Optimal annealing temperature prediction
  - 5' G quenching warning

- **Probe Position Optimization** (`core/qpcr/probe_position.py`)
  - Position analysis within amplicon
  - Distance from primers validation
  - Position scoring and recommendations

- **qPCR Amplicon Validation** (`core/qpcr/amplicon_qc.py`)
  - Length validation (70-150 bp optimal)
  - GC content validation (40-60%)
  - Secondary structure penalty estimation
  - Enhanced efficiency scoring

- **SYBR Melt Curve Prediction** (`core/qpcr/melt_curve.py`)
  - Amplicon Tm prediction
  - Melt curve shape simulation
  - Multiple peak detection
  - Quality grading (A-F)

- **Melt Curve Reports** (`core/qpcr/melt_report.py`)
  - Markdown report generation
  - CSV data export
  - JSON output

- **Public API Functions**
  - `simulate_probe_binding_api()` - Probe binding simulation
  - `predict_melt_curve_api()` - Melt curve prediction
  - `validate_qpcr_amplicon_api()` - Amplicon validation

- **Documentation**
  - `docs/features/probe-binding.md`
  - `docs/features/melt-curve.md`
  - `docs/tutorials/qpcr-advanced.md`
  - `examples/qpcr_taqman/`
  - `examples/qpcr_sybr/`

- **60 new unit tests** for qPCR module

---

## [0.4.3] - 2024-12-30

### Added

- **Tm Gradient Simulation Module** (`core/tm_gradient/`)
  - Nearest-neighbor thermodynamic Tm calculation
  - Temperature gradient simulation engine
  - Optimal annealing temperature prediction
  - Temperature sensitivity analysis
  - Binding efficiency curves

- **Batch Species-Check Enhancements** (`core/species/batch/`)
  - Batch input loader (directory, multi-FASTA)
  - SQLite alignment caching with TTL
  - Parallel species analysis (ThreadPoolExecutor)
  - CSV batch export and summary reports

- **CLI Commands**
  - `primerlab tm-gradient` for temperature simulation
  - `--primers-dir`, `--parallel`, `--no-cache` for species-check

- **Public API**
  - `simulate_tm_gradient_api()` function
  - `batch_species_check_api()` function

- **Configuration**
  - `tm_gradient_default.yaml`

- **Documentation**
  - `docs/features/tm-gradient.md`
  - `docs/tutorials/tm-gradient.md`
  - `examples/tm_gradient/`

---

## [0.4.2] - 2024-12-29

### Added

- **Species Specificity Module** (`core/species/`)
  - Multi-species FASTA loader
  - Primer binding site detection across species
  - Cross-reactivity scoring (0-100 scale)
  - Specificity matrix visualization
  - Off-target species detection

- **CLI Command**
  - `primerlab species-check` for cross-species primer validation
  - `--target`, `--offtargets`, `--format` options

- **Public API**
  - `check_species_specificity_api()` function
  
- **Documentation**
  - `docs/features/species-specificity.md`
  - ViennaRNA installation instructions

### Changed

- Updated README badges and features for v0.4.2

---

## [0.4.1] - 2024-12-26

### Added

- **Amplicon Analysis Module** (`core/amplicon/`)
  - Secondary structure prediction (ViennaRNA with fallback)
  - GC profile visualization (50bp window)
  - GC clamp analysis (5nt at ends)
  - Amplicon Tm prediction (nearest-neighbor)
  - Restriction site mapping (6 common enzymes)
  - Amplicon quality scoring (0-100, A-F grade)

- **CLI Flags**
  - `--amplicon-analysis` for `primerlab run`
  - `--template` for `primerlab check-compat` (overlap analysis)

- **Public API**
  - `analyze_amplicon()` function
  - `run_overlap_simulation()` function

- **Reports**
  - Amplicon JSON, Markdown, Excel reports
  - Overlap analysis JSON report

---

## [0.4.0] - 2024-12-25

### Added

- **Primer Compatibility Check Module** (`core/compat_check/`)
  - Cross-dimer detection between primer pairs
  - Tm uniformity scoring across sets
  - GC content consistency check
  - Multiplex compatibility scoring

- **CLI Command**
  - `primerlab check-compat` for primer set analysis
  - Excel and IDT plate export

- **In-silico Overlap Detection**
  - Virtual PCR simulation with overlap warnings
  - Multi-amplicon clash detection

- **Documentation**
  - `docs/features/compat_check.md`

### Changed

- Renamed internal module from `multiplex` to `compat_check`

---

## [0.3.5] - 2025-12-24

### Added

- **Tutorials** (`docs/tutorials/`)
  - Quick Start guide
  - PCR Walkthrough
  - qPCR Design
  - Off-target Tutorial
- **API Reference** (`docs/api/`)
  - public.md, insilico.md, report.md, models.md
- **Troubleshooting** (`docs/troubleshooting.md`)
- **Presets Documentation** (`docs/configuration/presets.md`)
- **Architecture Overview** (`docs/architecture.md`)
- `docs/features/report-generation.md`
- `docs/features/offtarget-detection.md`

### Changed

- Enhanced `README.md` with documentation table
- Updated `RELEASE_NOTES.md` to v0.3.5
- Updated `docs/cli/run.md` with --validate, --blast, --report flags
- Updated `docs/configuration/README.md` with offtarget/report sections
- Fixed broken links in `docs/features/README.md`
- Removed future/placeholder references

---

## [0.3.4] - 2025-12-24

### Added

- **Tm Correction for Mismatches** (`binding.py:calculate_corrected_tm`)
  - Configurable correction per mismatch (default: 2.5°C)
  - Weighted: 3' mismatches count 2x more
- **3' Stability Warning** (`binding.py:check_three_prime_stability`)
  - Warning jika ΔG < -9 (too stable) atau > -3 (too weak)
  - Configurable thresholds

### Changed

- Integrated new functions into `analyze_binding()`
- Exported new functions from `insilico/__init__.py`

---

## [0.3.3] - 2025-12-24

### Added

- **Report Generation Module** (`core/report/`)
  - `PrimerReport` and summary dataclasses (`models.py`)
  - `ReportGenerator` dengan method chaining (`generator.py`)
  - ASCII alignment visualization (`alignment_view.py`)
  - HTML export dengan dark/light mode toggle (`html_export.py`)
  - JSON export dengan filtering options (`json_export.py`)
  - Unified `ReportExporter` class

- **CLI Report Integration**
  - `--report` flag untuk generate enhanced report
  - `--report-format` (markdown, html, json)
  - `--report-output` untuk custom output path

### Changed

- Fixed all skipped tests (blast_cache, parallel_blast)
- Added `freezegun` as dev dependency
- Updated STRUCTURE.md with report module

### New CLI Flags

```bash
primerlab run --config my.yaml --report --report-format html --report-output report.html
```

---

## [0.3.2] - 2025-12-22

### Added

- **NCBI Web BLAST Fallback** (`tools/ncbi_blast.py`)
  - `--online` flag to force NCBI web BLAST
  - Rate limiting for web requests
- **Colored CLI Output** (`cli/formatter.py`)
  - Grade colors (A=green, F=red)
  - Output verbosity levels
- **BLAST Cache** (`tools/blast_cache.py`)
  - SQLite-based result caching with TTL
  - `--no-cache` flag to skip cache
- **Progress Indicators** (`cli/progress.py`)
  - Spinner and progress bar with ETA
- **Parallel BLAST** (`tools/parallel_blast.py`)
  - Multi-threaded batch processing
  - `--threads` option
- **Config Validation** (`config_validator.py`)
  - Helpful error messages for offtarget config

### New CLI Flags

```bash
primerlab blast --online --verbose --no-cache --threads 4 --timeout 300
```

---

## [0.3.1] - 2025-12-21

### Added

- **Complete BLAST Integration**
  - `--blast` and `--blast-db` flags for `primerlab run` command
  - `offtarget:` config section in YAML files
  - `check_offtargets()` public API function
  - `--batch`, `--db-info`, `--variants`, `--maf-threshold` CLI flags
- **SNP/Variant Check**
  - VCF parser with gzip support and MAF filtering (`tools/vcf_parser.py`)
  - BED parser for region filtering (`tools/bed_parser.py`)
  - Primer-SNP overlap detection with 3' impact assessment
  - Variant data models with impact levels (HIGH/MEDIUM/LOW)
- **Documentation**
  - `docs/cli/blast.md` - BLAST command usage
  - `examples/workflow_blast_variant.md` - End-to-end workflow

### New CLI Usage

```bash
primerlab run --config my.yaml --blast --blast-db genome.fasta
primerlab blast --db-info -d genome.fasta
primerlab blast -p primers.fasta -d genome.fasta --variants snps.vcf
```

---

## [0.3.0] - 2025-12-21

### Added

- **BLAST Integration** for off-target detection
- `primerlab blast` CLI command for primer specificity check
- `BlastWrapper` class with BLAST+ auto-detection
- `BiopythonAligner` fallback using `Bio.Align.PairwiseAligner`
- `PrimerAligner` unified interface (auto-selects BLAST+ or Biopython)
- `OfftargetFinder` for off-target binding site detection
- `SpecificityScorer` with grades (A-F) and risk levels
- `IntegratedPCRResult` combining in-silico and off-target results
- `specificity_report.md` and `blast_result.json` outputs
- Test database `examples/blast/test_db.fasta`

### New CLI Usage

```bash
primerlab blast -p primers.fasta -d database.fasta
primerlab blast -p "ATGC...,GCAT..." -d genome.fasta --target gene_x
```

---

## [0.2.5] - 2025-12-20

### Added

- Primer-dimer check between forward and reverse primers
- `check_primer_dimer()` function in binding module
- Extension time estimation for amplicons (1 min/kb)
- Primer-dimer section in markdown report
- Extension time in product details

### Changed

- `InsilicoPCRResult` now includes `primer_dimer` field
- `AmpliconPrediction` now includes `extension_time_sec` field

---

## [0.2.4] - 2025-12-20

### Added

- `--circular` flag for `primerlab insilico` command to treat templates as circular
- Version bump from 0.2.0 to 0.2.4
- `auto_validate` config option support in `advanced` section
- Validation results included in `result.json` output
- Documentation for `insilico` command

### Changed

- Improved in-silico output formatting

---

## [0.2.3] - 2025-12-19

### Added

- `--validate` / `-V` flag for `primerlab run pcr/qpcr` command
- `validate_primers()` function in public API (`primerlab.api.public`)
- `validate=True` parameter for `design_pcr_primers()` and `design_qpcr_assays()`
- In-silico validation results automatically added to workflow metadata

### Changed

- API functions now return validation data when enabled

---

## [0.2.2] - 2025-12-19

### Added

- Markdown report generation (`insilico_report.md`)
- Amplicon FASTA export (`predicted_amplicons.fasta`)
- Enhanced console alignment visualization
- Report module (`primerlab/core/insilico/report.py`)

### Changed

- CLI uses new report module for all insilico output
- Improved console formatting for binding results

---

## [0.2.1] - 2025-12-19

### Added

- IUPAC degenerate base support (R, Y, S, W, K, M, B, D, H, V, N)
- `bases_match()` function with IUPAC-aware comparison
- Circular template binding detection (across start-end boundary)
- Weighted likelihood scoring (3' mismatches penalized more)
- Centralized `reverse_complement()` supporting all IUPAC codes
- WSL-specific installation documentation

### Changed

- Moved `reverse_complement()` from binding.py/engine.py to sequence.py
- Updated tests for IUPAC compatibility

---

## [0.2.0] - 2025-12-18

### Added

- In-silico PCR simulation engine
- `primerlab insilico` CLI command
- Primer binding site analysis with Tm calculation
- Amplicon prediction with likelihood scoring
- Virtual PCR workflow (`InsilicoPCR` class)
- Support for JSON and FASTA primer input

### Changed

- Major version for new core feature

---

## [0.1.6] - 2025-12-17

### Added

- `primerlab stats` command for sequence analysis
- `--quiet` flag to suppress non-essential output
- Primer database integration (`primerlab history`)
- GC profile visualization (`primerlab plot`)

### Fixed

- Flaky CLI integration tests
- Deprecation warnings cleanup

---

## [0.1.5] - 2025-12-16

### Added

- Multi-FASTA batch processing (`primerlab batch-run --fasta`)
- Region masking support (`--mask` flag)
- Primer comparison tool (`primerlab compare`)
- Preset management (`primerlab preset list/show`)
- Config validation (`primerlab validate`)
- Export to vendor formats (IDT, Sigma, Thermo)

### Changed

- Improved batch summary reports

---

## [0.1.4] - 2025-12-15

### Added

- Enhanced error messages
- Audit log generation
- Result metadata

---

## [0.1.3] - 2025-12-14

### Added

- Multi-candidate reranking engine
- Custom primer naming patterns
- `primerlab health` command
- `primerlab init` command for template generation
- Rich console output

---

## [0.1.2] - 2025-12-13

### Added

- YAML configuration support
- Default config files for pcr/qpcr workflows

---

## [0.1.1] - 2025-12-12

### Fixed

- Installation issues
- Documentation updates

---

## [0.1.0] - 2025-12-11

### Added

- Initial release
- PCR primer design workflow
- qPCR assay design with probe
- Primer3-py integration
- Basic QC checks

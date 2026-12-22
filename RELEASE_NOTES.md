# PrimerLab v1.3.1

A bug-fix release. Two of the fixes affect results you may already have.

## Please re-check earlier results

- **`primerlab dimer-matrix`:** ΔG values were 1000 times too large (cal/mol
  shown as kcal/mol), so ordinary primer sets were graded F. Re-run any dimer
  matrix made with an earlier version.
- **qPCR probes:** the same unit error flagged probes with weak hairpins as too
  stable. Warnings such as `Probe hairpin ΔG (-906.15) too stable` were wrong.
- **Off-target settings in PCR configs:** `offtarget.evalue`, `identity` and
  `max_hits` were ignored, and the defaults were used instead. If you changed
  them, re-run the design. Results with the default settings are unchanged.

## Also fixed

- `primerlab raa` works without `--config` from any directory.
- The RAA summary shows the ranking score and the Primer3 penalty separately,
  instead of a penalty of 0.000 for every candidate. `summary.json` has both,
  as `final_score` and `p3_penalty`.
- The Docker and Singularity images include `RNAfold` and `RNAcofold`.
- The update check compares version numbers correctly and suggests
  `pip install --upgrade primerlab`.
- `primerlab run crispr` is gone from the help; it was never implemented.

Full list of changes: [CHANGELOG.md](CHANGELOG.md).

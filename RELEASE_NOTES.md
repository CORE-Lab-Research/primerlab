# PrimerLab v1.3.0

PrimerLab has a new name on PyPI, an important fix to off-target checking, and
a snap package.

## Renamed to `primerlab`

```bash
pip install primerlab
```

The import name and the `primerlab` command are unchanged. The repository is
now https://github.com/CORE-Lab-Research/primerlab (old links redirect) and the
container image is `ghcr.io/core-lab-research/primerlab`. The old
`primerlab-genomic` package on PyPI now just installs `primerlab`.

## Off-target checking: please re-check earlier results

In earlier versions, when `blastn` could not run, for example because the
database was a plain FASTA file that had never been indexed, the off-target
check found no hits and reported **perfect specificity (score 100, grade A)**.
If you relied on `primerlab blast` or the off-target section of a report,
results from those versions may not reflect a real search.

In 1.3.0:

- A search that fails is reported as failed: grade `N/A`, the pair is marked
  as not specific, and `primerlab blast` exits with status 1.
- A FASTA file given as the database is indexed with `makeblastdb`
  automatically and cached under `~/.primerlab/blastdb/`.
- `primerlab run --blast --blast-db <db>` now actually runs the check and
  writes it to `result.json`.

## Ranking change

QC-passing candidates are now ordered by PrimerLab's composite quality score,
with Primer3's penalty breaking ties. The same config can therefore pick a
different primer pair than 1.2. Set `qc.ranking_mode: penalty` to keep the old
order.

## Also in this release

- PDF reports work from a pip install (templates are packaged, and the PDF
  dependency is now `xhtml2pdf`).
- Snap package for Linux, bundling BLAST+ and ViennaRNA.
- Reproducible manuscript benchmarks in `benchmarks/`.

Full list of changes: [CHANGELOG.md](CHANGELOG.md).

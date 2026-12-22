# relion-origin

**Status: early working version. Install from GitHub; it is not on PyPI.**
All automated tests pass, and every command + the GUI has been verified end to end — but only
against a handful of real projects so far. See [Testing](testing.md) for how to try it against your own project.

A separate, optional companion to
[reliontree](https://github.com/LUKASinScience/reliontree) for the analyses
that need real per-particle STAR-table parsing — things reliontree
deliberately does *not* do, because reliontree stays dependency-free (pure
Python stdlib) so it always runs on a bare HPC login node with nothing
installed. This project accepts real dependencies (`starfile`, `numpy`,
`polars`/`duckdb`) in exchange for doing the heavier per-particle analysis
reliontree's core can't.

## Install

`reliontree` (>= 0.3.0) is a dependency and is not on PyPI yet, so `pip install -e .` alone fails with
`No matching distribution found for reliontree`. Install it first, from its checkout or from the tagged release:

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install "git+https://github.com/LUKASinScience/reliontree@v0.3.0"     # or: pip install -e ../reliontree
pip install -e .                                                         # relion-origin itself (+ starfile, numpy, pandas)
python -c "import relion_origin; print(relion_origin.__version__)"       # it is an importable module, not only a CLI
```

reliontree does not depend on relion-origin and never imports it: it works alone. relion-origin only hands it findings
through a file (`<project>/.reliontree/annotations/relion-origin.json`, written by `relion-origin-annotate <project>`);
reliontree shows them as pills on the job cards when the file exists.

## First commands

See [CHEATSHEET.md](https://github.com/LUKASinScience/relion-origin/blob/main/CHEATSHEET.md) for copy-paste commands (GUI, particle-flow tracking,
provenance matching, CTF QC, rerun helper, methods draft). Short
version:

```bash
cd relion-origin
pip install -e .                       # installs starfile + reliontree (>=0.3.0) + the console scripts
relion-origin /path/to/a/particles.star            # opens the QC GUI
relion-origin-rerun particles.star candidates.star # write a QC candidate subset
relion-origin-compare /path/to/project JobA JobB   # resolution before/after
relion-origin-methods particles.star               # draft a methods paragraph
relion-origin-annotate /path/to/project            # write orientation/QC findings for reliontree's job cards
```

or, without installing, straight from a checkout (see CHEATSHEET.md for the
full `PYTHONPATH` form).

## Why a separate project, not a reliontree feature

reliontree's whole value proposition is "runs anywhere, zero setup." The
features below need to read STAR tables with millions of rows (particle
sets) and join them across jobs by coordinate, not by a stable ID — that's
squarely `starfile`/`polars`/`duckdb` territory. Reinventing that inside
reliontree would either duplicate a well-maintained library or force every
reliontree user to accept a dependency they don't need for the (much more
common) job-tree-viewing use case.

## Relationship to reliontree

Standalone package, own `pyproject.toml`, own dependencies — not a
reliontree extra. Imports `reliontree` for pipeline-graph parsing
(`build_tree`, `find_project`) instead of re-parsing `default_pipeline.star`.

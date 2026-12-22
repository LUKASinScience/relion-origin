# What it does

What's built and working (`src/relion_origin/`):

- **`io.py`** — load a STAR file's particle table (`starfile` under the
  hood), with SPA/STA column aliasing (`rlnCoordinateX` vs.
  `rlnCenteredCoordinateXAngst`, `rlnMicrographName` vs. `rlnTomoName`).
  Also loads a RELION5-STA `*_tomograms.star` (tomogram dimensions +
  per-tilt CTF blocks) and converts RELION's corner-origin pixel
  coordinates to a tomogram-centered Angstrom frame.
- **`match.py`** — particle provenance where no stable ID exists: matches
  particles across STAR files by nearest 3D coordinate (+
  tomogram/micrograph name) within a tolerance, generalizing the technique
  the test dataset's own `transfer_lcc_values.py` used by hand. For STA
  data this needs the coordinate-centering correction from `io.py` (RELION
  and pytom/WarpTools use different coordinate origins) — verified against
  real data.
- **`ctf.py`** — STA-only: per-tomogram defocus/astigmatism summary from
  `io.load_tomograms_star`'s per-tilt CTF blocks, joined onto particles.
  Deliberately *not* a 1:1 reproduction of RELION's own per-particle
  geometric defocus (that formula lives only in RELION's C++ source) — it reports a simpler per-tomogram (not per-particle) defocus summary instead. Also flags
  tomograms/tilts with erratic defocus (`flag_inconsistent_tomograms`,
  `flag_inconsistent_tilts`) — the one lever with a published Angstrom
  number behind it (NovaCTF, up to 3.4 A).
- **`qc.py`** — per-class metric statistics, within-class outlier flagging
  (CTF/defocus/alignment-confidence), and "lost good particle" /
  "smuggled bad particle" candidate ranking — post-hoc, from existing STAR
  metadata, no RELION rerun needed. A candidate list to check, not a
  verdict: RELION doesn't store full multi-class likelihoods per particle,
  so confirming a candidate needs a targeted RELION rerun on the flagged
  subset.
- **`lineage.py`** — particle-flow tracking through the pipeline, built on
  `reliontree`'s job-DAG instead of re-parsing `default_pipeline.star`:
  particle counts per job, parent jobs, and loss versus the largest
  parent. Verified against the test project's own job outputs (see
  `tests/test_lineage.py`).
- **`rerun.py`/`rerun_cli.py`** (`relion-origin-rerun`) — writes a QC
  candidate list as a RELION-loadable particle subset STAR file, so a
  candidate is one command away from the targeted rerun that actually
  confirms it, instead of manual STAR editing. See [CHEATSHEET.md](https://github.com/LUKASinScience/relion-origin/blob/main/CHEATSHEET.md).
- **`compare.py`/`compare_cli.py`** (`relion-origin-compare`) — resolution
  before/after between two jobs (e.g. the original Refine3D vs. a rerun on
  a QC-filtered subset), via reliontree's own resolution parsing. This is
  how to actually generate the Angstrom evidence the literature is
  missing, instead of asserting it.
- **`methods.py`/`methods_cli.py`** (`relion-origin-methods`) — drafts a
  methods-section paragraph from whatever QC results are available
  (candidate counts, CTF-consistency flags, resolution comparison) —
  mirrors reliontree's own `methods` command. Not just convenience: a tool
  getting named in a paper's methods section is how a niche tool like this
  actually spreads.
- **`box_size.py`/`box_size_cli.py`** (`relion-origin-boxsize`) — aliasing-
  free particle-extraction box size (Warp/M's CTF-delocalization approach,
  ported from the author's own JavaScript calculator), sized against the
  project's real worst-case defocus from `ctf.py`/particle CTF data
  instead of a guessed value — a box sized for the mean defocus aliases
  exactly the highest-defocus tomograms/micrographs. Verified bit-for-bit
  against the original JS calculator.
- **`spatial.py`** — STA edge-distance QC (`edge_distance_sta`/
  `flag_near_edge`: particles near a tomogram's Z boundary get worse
  signal from thinner effective ice / harsher missing-wedge truncation
  there), an SPA counterpart (`edge_distance_spa`: particles near a
  micrograph's own image edge pick up extraction "fringe"/"barcode"
  interpolation artifacts — a distinct, community-confirmed failure mode), and particle-density-per-source outlier detection
  (`particle_density_outliers`, works for SPA micrographs or STA
  tomograms identically — flags a picking failure/contamination/empty
  grid square).
- **`orientation.py`** — angular-coverage QC (`angular_coverage_score`,
  standard spherical/directional statistics, Fisher et al. 1987): how
  clustered a class's viewing directions are, a missing-wedge/preferred-
  orientation red flag. Flags project-relative outliers, not an absolute
  cutoff — STA classes commonly sit at R=0.7-0.9 even when nothing's
  wrong, an absolute threshold would flag everything
- **`ctf.flag_dose_gaps()`** — flags tilt images whose cumulative-dose step
  doesn't look like a whole multiple of the tilt series' own per-tilt
  dose (missing/duplicated tilt proxy). Works on the *absolute* step size,
  not assuming dose increases monotonically down the block — RELION5's
  `tomograms.star` orders tilts by geometry, and a dose-symmetric scheme's
  dose genuinely falls then rises within one tomogram's block, confirmed
  on the test dataset
- **Optics-group QC is already free**: every `qc.py` function takes a
  `class_col` argument — `class_col="rlnOpticsGroup"` works today, no new
  code, including in the GUI (`--class-column`). Useful for
  multi-grid/multi-session facility projects.
- **`server.py`/`cli.py`** — the QC GUI (see [GUI](gui.md)).

Everything above works generically on any RELION STAR file with a class
column and numeric metric columns — it was built STA-first (that's the
only real project available while developing), but nothing in `io.py`,
`qc.py`, or `server.py` is STA-specific. Only `ctf.py` and the coordinate
centering in `match.py`/`io.py` are.

## Explicitly not planned

No STAR editor, no RELION GUI replacement, no particle picker, no
heterogeneity algorithm, no tomography framework, and no neural
classifier — see [ANTIDOTE](https://github.com/herzik-lab/ANTIDOTE) for
that (metadata-driven NN for 3D particle sorting; complementary to this
tool, not something to rebuild here).

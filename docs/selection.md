# Score-based selection: select, mics, sieve

Each particle gets a 0-1 QC score (average within-class rank of alignment confidence, significant samples,
log-likelihood and CTF max resolution; a relative ranking, not a probability). Three read-only commands use it:

```bash
relion-origin-sieve  /path/to/project --job Refine3D/jobNNN --keep-fraction 0.8   # judge the cut: removed per class / micrograph
relion-origin-join   target.star scores.star --columns rlnLCCmax -o out.star --pixel-size 10 --center-px CX CY CZ   # attach per-particle columns by 3-D position; refuses below 95 % matched
relion-origin-mics   /path/to/project --job Refine3D/jobNNN --csv                 # micrographs/tomograms, worst first
relion-origin-select /path/to/project --job Refine3D/jobNNN --keep-fraction 0.8 -o /elsewhere/selected.star
```

`relion-origin-select` is a dry run without `-o`, never overwrites, and writes the optics table unchanged plus the kept
rows with an extra column `rlnOriginQcScore`. `relion-origin-mics --annotate` and `relion-origin-annotate` write the
low-scoring micrograph/tomogram finding (`mics:`) into the reliontree annotations file. The `relion-origin-mics`
table also has a `reason` column per micrograph (kept count, threshold, mean score) so each ranking can be checked by hand.
Nothing is refined; these are candidates to inspect.

UNVERIFIED: whether RELION accepts the extra `rlnOriginQcScore` column in a real job is untested (forum reports say it
warns about an unknown label and keeps it). Checked on the written file only: `data_optics` is kept unchanged,
`data_particles` has the usual `loop_` / `_rlnXxx #n` headers. Try it on public tutorial data before relying on it.
The `mics:` in the annotations is just this tool's own label prefix for its micrograph finding, not a reliontree field.

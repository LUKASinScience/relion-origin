# GUI

Same pattern as reliontree, on purpose: a stdlib `http.server` only,
binding to `127.0.0.1`, no CDN scripts. That's what makes it work
identically on a local Mac, a workstation, and an HPC login node with no
browser and no open inbound port — on the login node, tunnel it from your
own machine:

```bash
ssh -L 8711:127.0.0.1:8711 user@cluster
```

then open `http://127.0.0.1:8711` locally. Nothing else needs installing
on the remote side beyond the Python dependencies (no X11, no separate
server process, no internet access required on the cluster). Point it at
a whole RELION project directory instead of a single STAR file to get a
job picker in the topbar (switches which job's particles you're looking
at without restarting the server).

Two things on the page:

- **Overview**: every project-wide QC dimension relion-origin can compute
  for the given file(s) — angular coverage, and (with `--tomograms-star`)
  CTF consistency, dose gaps, tomogram-edge distance, and a worst-case
  defocus hint for the box-size calculator — one row per signal, a
  color-coded badge, a one-line explanation.
- **Classes**: the actual point of the tool, and the actual unit a user
  thinks in — not a metric picker. Every class gets its own section: its
  average's thumbnail, its particle count, and the particles that stand
  out within it, already flagged (CTF resolution, defocus, alignment
  confidence, log-likelihood — whichever of those exist, no configuring
  required). One link downloads a cleaned STAR file with every flagged
  particle excluded, across all classes.

## Annotating the reliontree job tree

`relion-origin-annotate <project>` writes orientation findings (viewing-direction
clustering per class, angular coverage of a refinement) to
`<project>/.reliontree/annotations/relion-origin.json`; reliontree (>=0.2.0 plus
the annotations reader) shows them as pills on the job cards. The QC-candidate
share is deliberately not annotated: with the default median confidence threshold
it flags about half of all particles of any classification.

<div align="center">

# relion-origin

**Which particles in your RELION average actually earned their place?**

[![tests](https://github.com/LUKASinScience/relion-origin/actions/workflows/tests.yml/badge.svg)](https://github.com/LUKASinScience/relion-origin/actions/workflows/tests.yml)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue)](https://github.com/LUKASinScience/relion-origin/blob/main/pyproject.toml)
[![License: AGPL-3.0-or-later](https://img.shields.io/badge/license-AGPL--3.0--or--later-blue)](https://github.com/LUKASinScience/relion-origin/blob/main/LICENSE)
[![status: early](https://img.shields.io/badge/status-early_working_version-orange)](#status)

[![Open the guide](https://img.shields.io/badge/%F0%9F%93%96_Open_the_guide-2563eb?style=for-the-badge)](https://lukasinscience.github.io/relion-origin/)

[Install](#install) · [GUI](https://lukasinscience.github.io/relion-origin/gui/) · [What it does](https://lukasinscience.github.io/relion-origin/modules/) · [Cheatsheet](CHEATSHEET.md) · [reliontree](https://github.com/LUKASinScience/reliontree)

</div>

An optional companion to [reliontree](https://github.com/LUKASinScience/reliontree) for per-particle analysis of RELION STAR files (STA and SPA).

- **See the standouts:** a local browser GUI shows each class average with the particles flagged within it, as candidates to check, not a verdict
- **Act on it:** write the candidates or a score-based selection as STAR files, then compare resolution before and after a rerun
- **Check the data:** CTF consistency, dose gaps (STA), edge distance, particle density and angular coverage
- **Write it up:** a draft methods paragraph, and findings that reliontree shows on its job cards
- **Works on a cluster:** stdlib web server on `127.0.0.1`, reachable over an SSH tunnel

## Install

Needs Python 3.9 or newer and [reliontree](https://github.com/LUKASinScience/reliontree) >= 0.3.0, which is not on PyPI, so install it first:

```bash
pip install "git+https://github.com/LUKASinScience/reliontree@v0.3.0"
pip install "git+https://github.com/LUKASinScience/relion-origin"
relion-origin /path/to/relion_project --job Refine3D/job006   # QC GUI: which particles earned their place?
relion-origin-annotate /path/to/relion_project                # write findings that reliontree shows on its job cards
```

Virtual environment, checkout install and more commands: [guide](https://lukasinscience.github.io/relion-origin/).

## Status

**Early working version. Install from GitHub; it is not on PyPI.**
All automated tests pass, and every command + the GUI has been verified end to end — but only
against a handful of real projects so far. [Try it against your own project](https://lukasinscience.github.io/relion-origin/testing/) (STA or SPA)
before trusting the numbers generally.

## Credits and third-party material

- No third-party source code is bundled. Runtime dependencies keep their own licenses: starfile (BSD-3-Clause), numpy and
  pandas (BSD-3-Clause), all compatible with AGPL-3.0-or-later; reliontree is AGPL-3.0-or-later.
- The box-size calculator follows the CTF-delocalization approach of Warp/M (Tegunov et al.); the angular-sampling and
  regularisation heuristics are the textbook Crowther criterion and RELION's published guidance.
- Reading RELION's STAR/`.bild` files and calling its programs is plain use of RELION's documented file formats (RELION is GPL).
- Prior art is cited where relevant (RELION-Convergence-Inspector, ANTIDOTE); nothing was copied from it.

## License

AGPL-3.0-or-later, the same as [reliontree](https://github.com/LUKASinScience/reliontree), which it imports.

## The white rabbit

reliontree answers "what happened" — it's the mouse chasing the cheese
through the job tree, following the pipeline graph from raw movies to the
final map, one job at a time.

relion-origin asks a different question: inside the average RELION hands
you at the end, which particles actually earned their place? RELION's
Bayesian classification is a vote, not a verdict — it optimizes a
population-level likelihood, not a certificate for every single particle.
Some particles that ended up in your "good" class have a defocus so far off
or an alignment so ambiguous (low `rlnMaxValueProbDistribution`, high
`rlnNrOfSignificantSamples`) that they're dragging the average down. Others
got voted into the "bad" class by a marginal likelihood difference despite
having a sharp, well-aligned signal — good particles lost in the noise of
a population-level decision.

Chasing those down — the true particles hiding behind an average, as
opposed to the ones that just happened to get counted — is chasing the
white rabbit instead of the cheese. Different animal, different chase,
same burrow (the same STAR files, the same pipeline).

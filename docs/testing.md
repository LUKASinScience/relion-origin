# Testing

Automated tests: `pip install pytest && python -m pytest tests` (81 passed, 5 skipped on the author's machine,
2026-10-16; skips depend on optional data).

To try it on your own project before trusting the numbers (STA or SPA):

1. Run `relion-origin /path/to/relion_project --job <a finished Class3D/Refine3D job>` and open the GUI.
2. Compare the flagged particles with what you know: do they sit on ice contamination, carbon edges or tilt extremes?
3. `relion-origin-rerun particles.star candidates.star` writes the candidate subset; re-refine it and compare resolution
   with `relion-origin-compare /path/to/project JobA JobB`.
4. If a number looks wrong, open an issue with the RELION version and the job type.

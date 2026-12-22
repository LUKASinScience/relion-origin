"""Three CLIs on the per-particle QC score (see select.py): relion-origin-select, -mics, -sieve.
All read-only on the RELION project; only -o / --annotate write, and never inside a job directory."""

import argparse
import json
import sys
from pathlib import Path

from . import select as S
from .io import load_particles


def _args(prog, doc, argv, extra):
    p = argparse.ArgumentParser(prog=prog, description=doc)
    p.add_argument("project", help="RELION project directory (or a particles STAR file)")
    p.add_argument("--job", help='e.g. "Refine3D/job006" (default: last job with particles)')
    p.add_argument("--class-column", default="rlnClassNumber")
    extra(p)
    return p.parse_args(argv)


def _star(args):
    target = Path(args.project)
    if target.is_file():
        return target
    from .lineage import list_jobs_with_particles
    jobs = list_jobs_with_particles(target)
    if not jobs:
        sys.exit("no job with a particle STAR file under %s" % target)
    if args.job and args.job not in jobs:
        sys.exit("job %r not found. Available: %s" % (args.job, sorted(jobs)))
    return jobs[args.job or list(jobs)[-1]]


def _thr_args(p):
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--keep-fraction", type=float)
    g.add_argument("--min-score", type=float)


def _outside_jobs(project, out):
    """Exit when `out` would land inside a job folder of the project (a result file there looks like job output)."""
    project = Path(project)
    if not project.is_dir():
        return
    rel = Path(out).resolve().parent
    try:
        parts = rel.relative_to(project.resolve()).parts
    except ValueError:
        return
    if len(parts) >= 2 and parts[1].startswith("job"):
        sys.exit("refusing to write inside a job folder (%s/%s); choose a path outside the job directories" % (parts[0], parts[1]))


def _load(args):
    star = _star(args)
    df = load_particles(star)
    if args.class_column != "rlnClassNumber" and args.class_column not in df.columns:
        sys.exit("class column %r not found in %s" % (args.class_column, star))
    try:
        return star, df, S.score_particles(df, args.class_column)
    except ValueError as exc:
        sys.exit(str(exc))


def select_main(argv=None):
    def extra(p):
        _thr_args(p)
        p.add_argument("-o", "--output", help="write here (must not exist, must be outside the project's job dirs); default: dry run")
    a = _args("relion-origin-select", "Write a Select-style particles STAR with the best-scoring particles (dry run unless -o).", argv, extra)
    if a.output:
        _outside_jobs(a.project, a.output)
    star, df, score = _load(a)
    try:
        thr = S.threshold_for(score, a.keep_fraction, a.min_score)
    except ValueError as exc:
        sys.exit(str(exc))
    n = int((score >= thr).sum())
    print("%s: %d particles, threshold %.4f -> keep %d (%.1f%%), remove %d" % (star, len(df), thr, n, 100 * n / len(df), len(df) - n))
    if not a.output:
        print("dry run; add -o out.star to write")
        return
    try:
        S.write_selection(star, a.output, a.keep_fraction, a.min_score, a.class_column)
    except (FileExistsError, ValueError) as exc:
        sys.exit(str(exc))
    print("wrote %s (extra column %s)" % (a.output, S.SCORE_COL))


def mics_main(argv=None):
    def extra(p):
        p.add_argument("--keep-fraction", type=float, default=0.8, help="'good' = in the best this share overall (default 0.8)")
        p.add_argument("--min-score", type=float, help="'good' = score >= this (overrides --keep-fraction)")
        g = p.add_mutually_exclusive_group()
        g.add_argument("--json", action="store_true")
        g.add_argument("--csv", action="store_true")
        p.add_argument("--annotate", action="store_true",
                       help="merge findings into <project>/.reliontree/annotations/relion-origin.json (needs a project dir and --job)")
    a = _args("relion-origin-mics", "Rank micrographs/tomograms by particle count, good count and mean score (worst first).", argv, extra)
    star, df, score = _load(a)
    try:
        thr = S.threshold_for(score, None if a.min_score is not None else a.keep_fraction, a.min_score)
        t = S.mics_table(df, score, thr)
    except ValueError as exc:
        sys.exit(str(exc))
    if a.json:
        print(json.dumps(t.to_dict("records"), indent=1, default=float))
    elif a.csv:
        print(t.to_csv(index=False), end="")
    else:
        print("threshold %.4f; rank 1 = worst" % thr)
        print(t.head(30).to_string(index=False, float_format="%.3f"))
    if a.annotate:
        if not Path(a.project).is_dir() or not a.job:
            sys.exit("--annotate needs a project directory and --job")
        from .annotations import TOOL, write_annotations
        path = Path(a.project) / ".reliontree" / "annotations" / (TOOL + ".json")
        cur = json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}
        keep = [x for x in cur.get(a.job, []) if not x.get("label", "").startswith("mics:")]
        found = S.mics_findings(t)
        if not found:
            print("no micrograph/tomogram stands out at this threshold; no finding written for %s" % a.job, file=sys.stderr)
        cur[a.job] = keep + found
        cur = {k: v for k, v in cur.items() if v}
        print("annotations -> %s" % write_annotations(a.project, TOOL, cur), file=sys.stderr)


def sieve_main(argv=None):
    a = _args("relion-origin-sieve", "Judge a score threshold before re-refining: kept/removed, per class and per micrograph/tomogram.", argv, _thr_args)
    star, df, score = _load(a)
    try:
        thr = S.threshold_for(score, a.keep_fraction, a.min_score)
    except ValueError as exc:
        sys.exit(str(exc))
    r = S.sieve_report(df, score, thr, a.class_column)
    print("%s\nthreshold %.4f: keep %d, remove %d of %d" % (star, thr, r["kept"], r["removed"], r["total"]))
    for c in r.get("per_class", []):
        print("  class %s: remove %d of %d (%.0f%%)" % (c["class"], c["removed"], c["of"], 100 * c["fraction"]))
    if "per_source_top" in r:
        print("  %d sources lose all particles (of %d); most affected:" % (r["sources_losing_all"], r["sources_total"]))
        for s in r["per_source_top"]:
            print("    %s: %d of %d (%.0f%%)" % (s["name"], s["removed"], s["of"], 100 * s["fraction"]))


def join_main(argv=None):
    """relion-origin-join: attach per-particle columns from another STAR (for example template-matching scores) by position."""
    import argparse as ap
    from .join import write_joined
    p = ap.ArgumentParser(prog="relion-origin-join", description=write_joined.__doc__)
    p.add_argument("target", help="particles STAR that gets the columns")
    p.add_argument("source", help="STAR with the columns and centred Angstrom coordinates")
    p.add_argument("--columns", nargs="+", required=True, help="source columns to attach, e.g. rlnLCCmax")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--tolerance", type=float, default=1.0, help="Angstrom (default 1.0)")
    p.add_argument("--pixel-size", type=float, help="Angstrom/px of the target pixel coordinates (only if it has no centred Angstrom columns)")
    p.add_argument("--center-px", type=float, nargs=3, metavar=("CX", "CY", "CZ"), help="tomogram centre in pixels (only for pixel coordinates)")
    p.add_argument("--min-match", type=float, default=0.95, help="refuse to write below this matched share (default 0.95)")
    a = p.parse_args(argv)
    try:
        report = write_joined(a.target, a.source, a.out, a.columns, tolerance=a.tolerance, pixel_size=a.pixel_size,
                              center_px=a.center_px, min_match=a.min_match)
    except (ValueError, FileExistsError, FileNotFoundError) as exc:
        sys.exit(str(exc))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    select_main()

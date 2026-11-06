"""Per-particle QC score, Select-style STAR export, per-micrograph/tomogram
contribution ranking and a sieve-validation report. Nothing here runs RELION.

Score (own design, 0-1, higher = better): for every available metric the
particle's percentile rank *within its class* (so classes are not compared
with each other), averaged over the metrics. Metrics: alignment confidence
(rlnMaxValueProbDistribution, high good), rlnNrOfSignificantSamples (low good),
rlnLogLikeliContribution (high good), rlnCtfMaxResolution (low good). It is a
relative ranking inside one job, not a calibrated probability.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import starfile

from .io import resolve_column

# UNVERIFIED: that RELION reads this non-standard label without complaint was not tested in a real job. Forum reports say
# RELION warns "will ignore (but maintain) values for the unknown label" and carries on; the score is only informational.
# Verified from the written file: data_optics/data_particles blocks, loop_ with "_rlnXxx #n" headers, optics unchanged.
SCORE_COL = "rlnOriginQcScore"
METRICS = (  # column, higher_is_better
    ("rlnMaxValueProbDistribution", True),
    ("rlnNrOfSignificantSamples", False),
    ("rlnLogLikeliContribution", True),
    ("rlnCtfMaxResolution", False),
)


def score_particles(df, class_col="rlnClassNumber"):
    """Series (index of df) with the 0-1 score; raises ValueError if no metric column exists."""
    groups = df[class_col] if class_col in df.columns else pd.Series(1, index=df.index)
    if len(df) == 0:
        raise ValueError("particle table is empty")
    parts = []
    for col, high_good in METRICS:
        if col not in df.columns:
            continue
        v = pd.to_numeric(df[col], errors="coerce")
        pct = v.groupby(groups).rank(pct=True, method="average")
        parts.append(pct if high_good else 1 - pct + 1.0 / v.groupby(groups).transform("count"))
    if not parts:
        raise ValueError("no score metric column found; need one of %s" % [m for m, _ in METRICS])
    return pd.concat(parts, axis=1).mean(axis=1).clip(0, 1).fillna(0.0)


def threshold_for(score, keep_fraction=None, min_score=None):
    if (keep_fraction is None) == (min_score is None):
        raise ValueError("give exactly one of keep_fraction / min_score")
    if min_score is not None:
        return float(min_score)
    if not 0 < keep_fraction <= 1:  # (also rejects NaN)
        raise ValueError("keep_fraction must be in (0, 1]")
    return float(score.quantile(1 - keep_fraction))


def write_selection(star_in, out_path, keep_fraction=None, min_score=None, class_col="rlnClassNumber"):
    """Write optics (and any other non-particle blocks) unchanged + kept particle rows with the score appended.
    Refuses to overwrite. Returns (n_kept, n_total, threshold)."""
    out_path = Path(out_path)
    if out_path.exists():
        raise FileExistsError("%s exists; will not overwrite" % out_path)
    data = starfile.read(star_in)
    blocks = data if isinstance(data, dict) else {"particles": data}
    key = "particles" if "particles" in blocks else max(blocks, key=lambda k: len(blocks[k]))
    df = blocks[key]
    score = score_particles(df, class_col)
    thr = threshold_for(score, keep_fraction, min_score)
    keep = score >= thr
    if not keep.any():
        raise ValueError("0 particles pass threshold %.4f; nothing to write" % thr)
    kept = df[keep].copy()
    kept[SCORE_COL] = score[keep].round(5)
    out = dict(blocks)
    out[key] = kept
    starfile.write(out if isinstance(data, dict) else kept, out_path)
    return int(keep.sum()), len(df), thr


def mics_table(df, score, threshold):
    """One row per micrograph/tomogram: n, n_good (score >= threshold), good_fraction, mean_score; worst first."""
    src = resolve_column(df, "source_name")
    if src is None:
        raise ValueError("no rlnMicrographName / rlnTomoName column")
    t = pd.DataFrame({"name": df[src].values, "score": score.values})
    t["good"] = t["score"] >= threshold
    g = t.groupby("name").agg(n=("score", "size"), n_good=("good", "sum"), mean_score=("score", "mean"))
    g["good_fraction"] = g["n_good"] / g["n"]
    # per-micrograph rationale: the numbers behind the verdict, so it can be checked by hand
    g["reason"] = ["%d of %d particles score >= %.3f (%.0f%%); mean score %.3f" % (r.n_good, r.n, threshold, 100 * r.good_fraction, r.mean_score)
                   for r in g.itertuples()]
    g = g.sort_values(["mean_score", "n"]).reset_index()
    g.insert(0, "rank", np.arange(1, len(g) + 1))  # rank 1 = worst
    return g


def mics_findings(table, min_particles=10, z=2.5):
    """Annotation dicts (reliontree contract) listing sources with robustly low mean score."""
    t = table[table["n"] >= min_particles]
    if len(t) < 5:
        return []
    med = t["mean_score"].median()
    mad = 1.4826 * (t["mean_score"] - med).abs().median()
    if mad == 0:
        return []
    bad = t[(med - t["mean_score"]) / mad >= z]
    if bad.empty:
        return []
    names = ", ".join(bad["name"].astype(str).head(10))
    return [{"label": "mics: %d low-scoring source(s)" % len(bad), "level": "info",
             "detail": "%d of %d micrographs/tomograms have a mean particle score far below the median (robust z >= %.1f), "
                       "holding %d particles. Worst: %s. Candidates to inspect before dropping, not verdicts."
                       % (len(bad), len(t), z, int(bad["n"].sum()), names)}]


def sieve_report(df, score, threshold, class_col="rlnClassNumber", top=10):
    """Dict: kept/removed counts, removed per class (count, share of class), removed per source (top worst by removed count)."""
    removed = score < threshold
    rep = {"threshold": float(threshold), "total": len(df), "kept": int((~removed).sum()), "removed": int(removed.sum())}
    if class_col in df.columns:
        g = removed.groupby(df[class_col]).agg(["sum", "size"])
        rep["per_class"] = [{"class": k, "removed": int(r["sum"]), "of": int(r["size"]), "fraction": float(r["sum"] / r["size"])}
                            for k, r in g.iterrows()]
    src = resolve_column(df, "source_name")
    if src:
        g = removed.groupby(df[src]).agg(["sum", "size"]).sort_values("sum", ascending=False)
        g = g[g["sum"] > 0].head(top)
        rep["per_source_top"] = [{"name": str(k), "removed": int(r["sum"]), "of": int(r["size"]), "fraction": float(r["sum"] / r["size"])}
                                 for k, r in g.iterrows()]
        rep["sources_total"] = int(df[src].nunique())
        rep["sources_losing_all"] = int(((removed.groupby(df[src]).mean()) >= 1).sum())
    return rep

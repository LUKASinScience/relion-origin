"""Attach external per-particle columns (for example template-matching scores) from one STAR file to another by 3-D position.

The match is explicit and audited: per tomogram/micrograph, each target particle takes the nearest source particle within
`tolerance` Angstrom. The result says how many matched, how many source rows were claimed twice and how far the matches are,
and `join_scores` refuses (ValueError) when too few matched, so a wrong coordinate convention cannot quietly produce a file
full of NaN. Nothing here runs RELION.

Coordinates: the source needs centred Angstrom columns (rlnCenteredCoordinateX/Y/ZAngst). The target may have those too,
or pixel coordinates (rlnCoordinateX/Y/Z), which then need `pixel_size` and `center_px` (the tomogram centre in pixels,
(nx/2, ny/2, nz/2) of the tomogram those pixels belong to; one value for all tomograms, so only for equally sized ones).
"""

import os
import re

import numpy as np
import pandas as pd
import starfile

from .io import load_particles

_CENTERED = ("rlnCenteredCoordinateXAngst", "rlnCenteredCoordinateYAngst", "rlnCenteredCoordinateZAngst")
_PIXEL = ("rlnCoordinateX", "rlnCoordinateY", "rlnCoordinateZ")
_NAME = ("rlnTomoName", "rlnMicrographName")


def normalize_name(name):
    """Tomogram/micrograph key without folder, extension and a trailing pixel-size tag, so `ts_01.tomostar`, `ts_01_11.06Apx`
    and `ts_01.mrc` are the same tomogram."""
    base = os.path.basename(str(name))
    base = re.sub(r"\.(tomostar|mrcs?|st|star)$", "", base)
    return re.sub(r"_[0-9.]+A(px)?$", "", base)


def _name_col(df, what):
    for c in _NAME:
        if c in df.columns:
            return c
    raise ValueError("%s table has no rlnTomoName / rlnMicrographName column" % what)


def _angstrom(df, what, pixel_size, center_px):
    if all(c in df.columns for c in _CENTERED):
        return df[list(_CENTERED)].to_numpy(float)
    if all(c in df.columns for c in _PIXEL):
        if not pixel_size or center_px is None:
            raise ValueError("%s table has pixel coordinates only: pass pixel_size and center_px (tomogram centre in pixels)" % what)
        return (df[list(_PIXEL)].to_numpy(float) - np.asarray(center_px, float)) * float(pixel_size)
    raise ValueError("%s table has neither centred Angstrom nor pixel coordinates" % what)


def _nearest(a, b, chunk=2000):
    """For each row of a: (index of the nearest row of b, distance). Chunked brute force, no extra dependency."""
    idx = np.empty(len(a), int)
    dist = np.empty(len(a))
    for i in range(0, len(a), chunk):
        d = ((a[i:i + chunk, None, :] - b[None, :, :]) ** 2).sum(-1)
        j = d.argmin(1)
        idx[i:i + chunk], dist[i:i + chunk] = j, np.sqrt(d[np.arange(len(j)), j])
    return idx, dist


def join_scores(target, source, columns, tolerance=1.0, pixel_size=None, center_px=None, min_match=0.95):
    """(joined target DataFrame, report dict). `columns`: source columns to attach (same names). Raises ValueError when the
    share of matched target particles is below `min_match` or a column is missing."""
    missing = [c for c in columns if c not in source.columns]
    if missing:
        raise ValueError("source table lacks columns: %s" % missing)
    t_name, s_name = _name_col(target, "target"), _name_col(source, "source")
    t_xyz = _angstrom(target, "target", pixel_size, center_px)
    s_xyz = _angstrom(source, "source", None, None)
    pos = np.full(len(target), -1)
    dist = np.full(len(target), np.inf)
    t_names = np.array([normalize_name(n) for n in target[t_name]], dtype=object)
    s_names = np.array([normalize_name(n) for n in source[s_name]], dtype=object)
    if len(target) and not (set(t_names) & set(s_names)):
        raise ValueError("no tomogram/micrograph name of the target occurs in the source (after dropping folder, extension and a "
                         "_<pixel size>Apx tag). Target e.g. %s, source e.g. %s; nothing written."
                         % (sorted(set(t_names))[:2], sorted(set(s_names))[:2]))
    for name in pd.unique(t_names):
        ti, si = np.flatnonzero(t_names == name), np.flatnonzero(s_names == name)
        if len(si) == 0:
            continue
        j, d = _nearest(t_xyz[ti], s_xyz[si])
        pos[ti], dist[ti] = si[j], d
    ok = dist <= tolerance
    claimed = pd.Series(pos[ok]).value_counts()
    report = {"target": len(target), "matched": int(ok.sum()), "unmatched": int((~ok).sum()),
              "source_rows_claimed_twice": int((claimed > 1).sum()),
              "median_distance": float(np.median(dist[ok])) if ok.any() else None,
              "max_distance": float(dist[ok].max()) if ok.any() else None, "tolerance": tolerance,
              "names_not_in_source": len(set(t_names) - set(s_names))}
    if len(target) == 0 or ok.mean() < min_match:
        hint = ("%d tomogram name(s) of the target are missing in the source; " % report["names_not_in_source"]) if report["names_not_in_source"] else ""
        raise ValueError(hint + "only %d of %d target particles matched within %g A (need %.0f %%): the coordinate convention probably differs "
                         "(centred vs. pixel coordinates, pixel size (use the optics value, not a rounded one), tomogram centre); nothing written. %s"
                         % (report["matched"], len(target), tolerance, 100 * min_match, report))
    out = target.copy()
    for c in columns:
        vals = source[c].to_numpy()
        out[c] = np.where(ok, vals[np.where(ok, pos, 0)], np.nan) if np.issubdtype(vals.dtype, np.number) else \
            pd.Series(np.where(ok, vals[np.where(ok, pos, 0)], ""), index=out.index)
    return out, report


def write_joined(target_star, source_star, out_path, columns, **kw):
    """Join and write the target STAR with the columns appended (other blocks, e.g. optics, unchanged). Refuses to overwrite."""
    from pathlib import Path
    out_path = Path(out_path)
    if out_path.exists():
        raise FileExistsError("%s exists; will not overwrite" % out_path)
    data = starfile.read(target_star)
    blocks = data if isinstance(data, dict) else {"particles": data}
    key = "particles" if "particles" in blocks else max(blocks, key=lambda k: len(blocks[k]))
    joined, report = join_scores(blocks[key], load_particles(source_star), columns, **kw)
    blocks = dict(blocks)
    blocks[key] = joined
    starfile.write(blocks if isinstance(data, dict) else joined, out_path)
    return report


if __name__ == "__main__":
    from .select_cli import join_main
    join_main()

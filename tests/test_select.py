"""Synthetic tests for select.py / select_cli.py."""

import json

import numpy as np
import pandas as pd
import pytest
import starfile

from relion_origin import select as S
from relion_origin.select_cli import mics_main, select_main, sieve_main


def _make(tmp_path, n=400):
    rng = np.random.default_rng(1)
    mic = rng.integers(0, 10, n)
    conf = rng.uniform(0.2, 1, n)
    conf[mic == 0] = rng.uniform(0, 0.1, (mic == 0).sum())  # micrograph 0 is bad
    df = pd.DataFrame({
        "rlnMicrographName": ["mic%02d.mrc" % m for m in mic],
        "rlnClassNumber": rng.integers(1, 3, n),
        "rlnMaxValueProbDistribution": conf,
        "rlnNrOfSignificantSamples": rng.integers(1, 20, n),
        "rlnImageName": ["%06d@p.mrcs" % i for i in range(n)],
    })
    optics = pd.DataFrame({"rlnOpticsGroup": [1], "rlnImagePixelSize": [1.0]})
    path = tmp_path / "particles.star"
    starfile.write({"optics": optics, "particles": df}, path)
    return path, df


def test_score_range_and_direction(tmp_path):
    _, df = _make(tmp_path)
    s = S.score_particles(df)
    assert s.between(0, 1).all()
    assert s[df.rlnMicrographName == "mic00.mrc"].mean() < s.mean()
    with pytest.raises(ValueError):
        S.score_particles(df[["rlnClassNumber"]])


def test_select_dry_run_then_write_and_no_overwrite(tmp_path, capsys):
    path, df = _make(tmp_path)
    out = tmp_path / "out.star"
    select_main([str(path), "--keep-fraction", "0.8"])
    assert not out.exists() and "dry run" in capsys.readouterr().out
    select_main([str(path), "--keep-fraction", "0.8", "-o", str(out)])
    d = starfile.read(out)
    assert set(d) == {"optics", "particles"}
    p = d["particles"]
    assert 0.78 * len(df) <= len(p) <= 0.82 * len(df)
    assert S.SCORE_COL in p.columns and set(df.columns) <= set(p.columns)
    assert p.set_index("rlnImageName").loc[:, "rlnMaxValueProbDistribution"].notna().all()
    with pytest.raises(SystemExit):
        select_main([str(path), "--keep-fraction", "0.8", "-o", str(out)])
    with pytest.raises(SystemExit):  # both / neither
        select_main([str(path)])


def test_mics_ranking_json_and_annotate(tmp_path, capsys):
    path, df = _make(tmp_path)
    proj = tmp_path / "proj"
    proj.mkdir()
    t = S.mics_table(df, S.score_particles(df), 0.5)
    assert t.iloc[0]["name"] == "mic00.mrc" and t.iloc[0]["rank"] == 1
    assert t["n"].sum() == len(df)
    mics_main([str(path), "--json"])
    assert json.loads(capsys.readouterr().out)[0]["name"] == "mic00.mrc"
    assert S.mics_findings(t, min_particles=5)[0]["label"].startswith("mics:")


def test_sieve(tmp_path, capsys):
    path, df = _make(tmp_path)
    s = S.score_particles(df)
    r = S.sieve_report(df, s, 0.5)
    assert r["kept"] + r["removed"] == len(df)
    assert sum(c["removed"] for c in r["per_class"]) == r["removed"]
    sieve_main([str(path), "--min-score", "0.5"])
    assert "remove" in capsys.readouterr().out


def _project(tmp_path):
    """Minimal fake project: pipeline file + one Refine3D job with a data star (10 sources, one bad)."""
    path, df = _make(tmp_path)
    proj = tmp_path / "proj"
    job = proj / "Refine3D" / "job001"
    job.mkdir(parents=True)
    (job / "particles.star").write_bytes(path.read_bytes())
    return proj, job


def test_mics_annotate_merges_and_survives_rewrite(tmp_path, monkeypatch):
    from relion_origin import annotations as A
    from relion_origin import lineage
    proj, job = _project(tmp_path)
    monkeypatch.setattr(lineage, "list_jobs_with_particles", lambda p: {"Refine3D/job001": job / "particles.star"})
    ann = proj / ".reliontree" / "annotations" / "relion-origin.json"
    A.write_annotations(proj, A.TOOL, {"Refine3D/job001": [{"label": "views", "level": "info", "detail": "x"}]})
    mics_main([str(proj), "--job", "Refine3D/job001", "--annotate"])
    labels = [x["label"] for x in json.loads(ann.read_text())["Refine3D/job001"]]
    assert "views" in labels and any(l.startswith("mics:") for l in labels)
    mics_main([str(proj), "--job", "Refine3D/job001", "--annotate"])  # idempotent
    labels = [x["label"] for x in json.loads(ann.read_text())["Refine3D/job001"]]
    assert sum(l.startswith("mics:") for l in labels) == 1


def test_annotate_particles_pipeline_keeps_mics(tmp_path, monkeypatch):
    """annotate_project must include the mics finding (build_tree stubbed; no RELION project needed)."""
    import sys, types
    from relion_origin import annotations as A
    from relion_origin import lineage
    proj, job = _project(tmp_path)
    fake = types.SimpleNamespace(
        build_tree=lambda p: {"job_dirs": {"Refine3D/job001": job}, "options": {}, "experiment": {"type": "spa"}},
        ordered_jobs=lambda t: ["Refine3D/job001"])
    monkeypatch.setitem(sys.modules, "reliontree", fake)
    monkeypatch.setattr(lineage, "find_particle_file", lambda d: job / "particles.star")
    res, skipped = A.annotate_project(proj)
    assert not skipped
    assert any(x["label"].startswith("mics:") for x in res["Refine3D/job001"])


def test_edge_cases(tmp_path):
    path, df = _make(tmp_path)
    s = S.score_particles(df)
    with pytest.raises(ValueError):
        S.score_particles(df.iloc[:0])  # empty table
    with pytest.raises(ValueError):
        S.mics_table(df.drop(columns="rlnMicrographName"), s, 0.5)  # no source column -> clear message
    with pytest.raises(ValueError):
        S.threshold_for(s, keep_fraction=float("nan"))
    with pytest.raises(ValueError):  # nothing passes
        S.write_selection(path, tmp_path / "x.star", min_score=2.0)
    # single-table STAR without optics block, and a table missing the class column
    plain = tmp_path / "plain.star"
    starfile.write(df.drop(columns="rlnClassNumber"), plain)
    assert S.write_selection(plain, tmp_path / "plain_out.star", keep_fraction=0.5)[0] > 0
    assert S.SCORE_COL in starfile.read(tmp_path / "plain_out.star").columns


def test_written_star_is_relion_shaped(tmp_path):
    path, df = _make(tmp_path)
    S.write_selection(path, tmp_path / "o.star", keep_fraction=0.5)
    txt = (tmp_path / "o.star").read_text()
    assert "data_optics" in txt and "data_particles" in txt and "loop_" in txt
    assert "_rlnOriginQcScore #" in txt and "_rlnImageName #" in txt
    assert starfile.read(tmp_path / "o.star")["optics"].equals(starfile.read(path)["optics"])


def test_mics_reason(tmp_path):
    _, df = _make(tmp_path)
    t = S.mics_table(df, S.score_particles(df), 0.5)
    assert "score >= 0.500" in t.iloc[0]["reason"]


def test_select_refuses_output_inside_a_job_folder_and_unknown_class_column(tmp_path):
    path, _ = _make(tmp_path)
    proj = tmp_path / "proj"
    (proj / "Refine3D" / "job006").mkdir(parents=True)
    (proj / "Refine3D" / "job006" / "run_data.star").write_text(path.read_text())
    inside = proj / "Refine3D" / "job006" / "x.star"
    with pytest.raises(SystemExit, match="inside a job folder"):
        select_main([str(proj), "--job", "Refine3D/job006", "--keep-fraction", "0.8", "-o", str(inside)])
    assert not inside.exists()
    with pytest.raises(SystemExit, match="class column"):
        select_main([str(path), "--keep-fraction", "0.8", "--class-column", "rlnFoo"])


def test_rerun_refuses_to_overwrite(tmp_path):
    from relion_origin.rerun_cli import main as rerun_main
    path, _ = _make(tmp_path)
    out = tmp_path / "cand.star"
    out.write_text("keep me")
    with pytest.raises(SystemExit, match="will not overwrite"):
        rerun_main([str(path), str(out)])
    assert out.read_text() == "keep me"

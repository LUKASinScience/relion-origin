"""Synthetic end-to-end checks of the CLI/GUI main paths."""

import pandas as pd
import starfile

from relion_origin import cli, lineage, rerun_cli, server
from relion_origin.ctf import attach_tomogram_ctf
from relion_origin.spatial import edge_distance_sta


def _particles(n=40):
    return pd.DataFrame({
        "rlnTomoName": ["ts1"] * n,
        "rlnCenteredCoordinateXAngst": [0.0] * (n - 1) + [-495.0],
        "rlnCenteredCoordinateYAngst": [10.0] * n,
        "rlnCenteredCoordinateZAngst": [-10.0] * n,
        "rlnClassNumber": [1, 2] * (n // 2),
        "rlnMaxValueProbDistribution": [i / n for i in range(n)],
        "rlnOpticsGroup": [1] * n,
    })


def _star(path, df):
    starfile.write({"optics": pd.DataFrame({"rlnOpticsGroup": [1], "rlnVoltage": [300.0]}), "particles": df}, path)
    return path


def test_sta_tomograms_star_works_with_rlnTomoName_and_centred_coordinates():
    df = _particles()
    ctf = {"ts1": pd.DataFrame({"rlnDefocusU": [30000.0, 31000.0], "rlnDefocusV": [30000.0, 31000.0]})}
    assert attach_tomogram_ctf(df, ctf)["_tomoDefocusMean"].iloc[0] == 30500
    dims = pd.DataFrame({"rlnTomoSizeX": [1000], "rlnTomoSizeY": [1000], "rlnTomoSizeZ": [500],
                         "rlnTomoTiltSeriesPixelSize": [1.0]}, index=["ts1"])
    dist = edge_distance_sta(df, dims)["_edgeDistanceMin_angst"]
    assert dist.iloc[0] == 240 and dist.iloc[-1] == 5


def test_rerun_output_keeps_optics(tmp_path):
    out = tmp_path / "out.star"
    rerun_cli.main([str(_star(tmp_path / "in.star", _particles())), str(out)])
    data = starfile.read(out)
    assert list(data) == ["optics", "particles"] and len(data["particles"])


def test_export_keeps_optics_and_drops_internal_columns(tmp_path):
    src = _star(tmp_path / "in.star", _particles())
    df = _particles().assign(_tomoDefocusMean=1.0)
    out = tmp_path / "clean.star"
    out.write_bytes(server._export_bytes(df.iloc[:5], src))
    data = starfile.read(out)
    assert list(data) == ["optics", "particles"] and len(data["particles"]) == 5
    assert "_tomoDefocusMean" not in data["particles"]


def test_project_gui_opens_last_job_that_has_classes(tmp_path, monkeypatch):
    (tmp_path / "a").mkdir()
    jobs = {"Class3D/job001": _star(tmp_path / "a" / "c.star", _particles()),
            "Extract/job002": _star(tmp_path / "a" / "e.star", _particles().drop(columns="rlnClassNumber"))}
    seen = {}
    monkeypatch.setattr(lineage, "list_jobs_with_particles", lambda p: jobs)
    monkeypatch.setattr(cli, "serve", lambda df, **kw: seen.update(kw))
    cli.main([str(tmp_path)])
    assert seen["current_job"] == "Class3D/job001"


def test_continued_run_is_newer_than_original(tmp_path):
    for name in ("run_it025_data.star", "run_ct25_it040_data.star"):
        (tmp_path / name).write_text("")
    assert lineage.find_particle_file(tmp_path).name == "run_ct25_it040_data.star"

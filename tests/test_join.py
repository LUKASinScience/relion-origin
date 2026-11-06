"""Synthetic tests for join.py / relion-origin-join: the audited position match."""
import numpy as np
import pandas as pd
import pytest
import starfile

from relion_origin.join import join_scores
from relion_origin.select_cli import join_main


def _tables(n=30, px=10.0, centre=(25.0, 30.0, 15.0)):
    rng = np.random.default_rng(0)
    pix = rng.uniform(0, 50, (n, 3))                                   # target: pixel coordinates
    cen = (pix - np.array(centre)) * px                                # the source's centred Angstrom coordinates
    names = ["ts%d" % (i % 3) for i in range(n)]
    target = pd.DataFrame({"rlnTomoName": names, "rlnCoordinateX": pix[:, 0], "rlnCoordinateY": pix[:, 1], "rlnCoordinateZ": pix[:, 2]})
    source = pd.DataFrame({"rlnTomoName": names, "rlnCenteredCoordinateXAngst": cen[:, 0] + 0.2, "rlnCenteredCoordinateYAngst": cen[:, 1],
                           "rlnCenteredCoordinateZAngst": cen[:, 2], "rlnLCCmax": np.linspace(0.1, 0.9, n)})
    return target, source


def test_match_with_the_right_centre():
    t, s = _tables()
    out, rep = join_scores(t, s.sample(frac=1, random_state=1), ["rlnLCCmax"], pixel_size=10.0, center_px=(25, 30, 15))
    assert rep["matched"] == 30 and rep["source_rows_claimed_twice"] == 0 and rep["max_distance"] < 0.5
    assert np.allclose(out["rlnLCCmax"], s["rlnLCCmax"])


def test_wrong_centre_refuses_instead_of_writing_nan():
    t, s = _tables()
    with pytest.raises(ValueError, match="nothing written"):
        join_scores(t, s, ["rlnLCCmax"], pixel_size=10.0, center_px=(0, 0, 0))


def test_pixel_coordinates_need_pixel_size_and_centre():
    t, s = _tables()
    with pytest.raises(ValueError, match="pixel_size and center_px"):
        join_scores(t, s, ["rlnLCCmax"])


def test_partial_match_below_threshold_and_duplicates():
    t, s = _tables()
    s = s.iloc[:20]                                                    # a third of the targets has no source particle
    with pytest.raises(ValueError):
        join_scores(t, s, ["rlnLCCmax"], pixel_size=10.0, center_px=(25, 30, 15))
    out, rep = join_scores(t, s, ["rlnLCCmax"], pixel_size=10.0, center_px=(25, 30, 15), min_match=0.5)
    assert rep["unmatched"] == 10 and out["rlnLCCmax"].isna().sum() == 10


def test_cli_writes_and_never_overwrites(tmp_path, capsys):
    t, s = _tables()
    starfile.write({"optics": pd.DataFrame({"rlnOpticsGroup": [1]}), "particles": t}, tmp_path / "t.star")
    starfile.write(s, tmp_path / "s.star")
    args = [str(tmp_path / "t.star"), str(tmp_path / "s.star"), "--columns", "rlnLCCmax", "-o", str(tmp_path / "o.star"),
            "--pixel-size", "10", "--center-px", "25", "30", "15"]
    join_main(args)
    got = starfile.read(tmp_path / "o.star")
    assert "optics" in got and len(got["particles"]) == 30 and not got["particles"]["rlnLCCmax"].isna().any()
    with pytest.raises(SystemExit):
        join_main(args)                                                # exists


def test_tomogram_names_are_normalised_and_a_name_mismatch_is_reported_as_such():
    from relion_origin.join import normalize_name
    assert normalize_name("a/ts_01.tomostar") == normalize_name("ts_01_11.06Apx") == normalize_name("ts_01.mrc") == "ts_01"
    t, s = _tables()
    t["rlnTomoName"] = t["rlnTomoName"] + ".tomostar"
    s["rlnTomoName"] = s["rlnTomoName"] + "_11.06Apx"
    out, rep = join_scores(t, s, ["rlnLCCmax"], pixel_size=10.0, center_px=(25, 30, 15))
    assert rep["matched"] == 30
    s["rlnTomoName"] = "other"
    with pytest.raises(ValueError, match="no tomogram/micrograph name"):
        join_scores(t, s, ["rlnLCCmax"], pixel_size=10.0, center_px=(25, 30, 15))

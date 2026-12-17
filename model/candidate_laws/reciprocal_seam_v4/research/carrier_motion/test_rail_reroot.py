"""Controls for the change of silent home and the reflected endpoint charts."""

import numpy as np
import pytest

from . import rail_reroot as rr
from .rail_motion import read


def test_no_port_table_in_rank_test():
    r = read("rail_reroot")
    for a in r["arms"].values():
        raw = np.array(a["counts"])
        # Extract each conditional endpoint by an independent least-squares fit
        # over all six returns. No port dictionary enters the calculation.
        p = raw[:, :, 0, 0] / r["copies"]
        y = (raw[:, :, :, 2] - raw[:, :, :, 1]) / r["copies"]
        answers = []
        for k, (i, j) in enumerate(r["edges"]):
            z = np.linalg.lstsq(np.c_[p[j], -p[i]], y[i] - y[j], rcond=None)[0]
            assert abs(z - a["angles"][k]["ends"]).max() < 0.01
            answers.append(z)
        answers = np.asarray(answers)
        pooled = answers.mean(1)
        reversing = (answers[:, 0] - answers[:, 1]) / 2
        assert np.linalg.norm(pooled[:6]) < 0.01
        assert np.linalg.norm(pooled[6:] - pooled[6]) < 0.01
        assert np.linalg.norm(pooled[6]) > 0.44
        assert np.linalg.svd(reversing, compute_uv=False)[-1] < 0.01
        assert (
            np.linalg.svd(
                np.vstack([reversing, pooled[6] - pooled[2]]), compute_uv=False
            )[-1]
            > 0.3
        )
        assert len(rr.contrast(raw, 1)) == 4
        with pytest.raises(ValueError, match="Independent"):
            rr.contrast(raw, 0)
        with pytest.raises(ValueError, match="independent variation"):
            rr.recover(np.repeat(raw[:, :1], 6, axis=1), r["edges"])


def test_plane_and_normal_from_the_two_ports():
    r = read("rail_reroot")
    s = read("rail_pool")
    code = np.array(s["probes"]) / s["grid"]
    Z = code[np.asarray(r["arms"]["Q"]["ports"])]
    front = -Z[:, 0] / 2
    back = Z[:, 1] / 2
    even = (front - back) / 2
    odd = (front + back) / 2
    np.testing.assert_allclose(front @ front.T, back @ back.T, atol=1.0e-8, rtol=0)
    np.testing.assert_allclose(odd @ even.T, 0, atol=1.0e-8, rtol=0)
    assert np.linalg.matrix_rank(odd, tol=1.0e-7) == 2
    assert np.linalg.matrix_rank(front, tol=1.0e-7) == 3
    np.testing.assert_allclose(
        even[6:] @ even[6:].T, (5 - np.sqrt(5)) / 10, atol=1.0e-8, rtol=0
    )


def test_silent_reference_replayed():
    r = rr.make()
    saved = read("rail_reroot")
    assert r["risk_with_field_comparison"] < 0.00007
    for k, v in r["arms"].items():
        for key in (
            "counts",
            "contrast_minors",
            "affine_minors",
            "normal_squared",
            "ports",
        ):
            assert v[key] == saved["arms"][k][key]
        assert v["peak_held"] < 0.000477
        assert v["peak_population"] < 0.000183

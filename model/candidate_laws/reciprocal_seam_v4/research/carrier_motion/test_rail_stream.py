"""Recover current without the simulator or coordinate construction."""

import json

import numpy as np
import pytest
import sympy as sy

from . import rail_stream as stream
from .rail_motion import read


def test_flux_by_removing_one_link_at_a_time():
    s = read("rail_stream")
    r = read("rail_charge_map")
    assert s["simultaneous_risk"] < 0.002
    for panel in s["panels"].values():
        count = np.array(
            [
                [dict(row["bins"])[key % r["modulus"]] for key in r["homes"]]
                for row in panel["records"]
            ]
        )
        flow = np.array(panel["net_numerators"])
        assert (count.sum(axis=1) == s["copies_per_stop"]).all()
        for j, (a, b) in enumerate(s["edge_order"]):
            reach = {b}
            for _ in range(11):
                for u, v in s["edge_order"]:
                    if (u, v) != (a, b) and reach & {u, v}:
                        reach |= {u, v}
            assert a not in reach
            idx = [s["order"].index(x) for x in reach]
            assert np.array_equal(np.diff(count[:, idx].sum(axis=1)), flow[:, j])
        delta = np.diff(np.asarray(panel["mean_positions"])[::5], axis=0)[
            s["selected_displacements"]
        ]
        assert np.linalg.svd(delta, compute_uv=False)[-1] > 0.049
        assert panel["held_tap_max_error"] < 0.000137
        assert panel["inactive_max"] < 0.001 and panel["shifted_schedule_max"] > 0.49
        # Flattening leaves all integer currents unchanged and destroys the rank check.
        plane = sy.Matrix([[i, i**2] for i in range(11)])
        with pytest.raises(ValueError, match="unresolved"):
            stream.rank_margin(count, plane * plane.T)


def test_source_and_closed_cycle_controls():
    P, B = stream.tree(stream.Cut())
    with pytest.raises(ValueError, match="conserved"):
        stream.net(np.array([[0] * 11, [1] * 11]), P, B)
    # Adding a bypass would let the same endpoint changes hide a circulation.
    extra = np.vstack((B, B[0] + B[1]))
    assert np.array_equal(extra[0] + extra[1] - extra[-1], np.zeros(11))


def test_replay():
    got = json.loads(json.dumps(stream.make()))
    frozen = read("rail_stream")
    for k in ("P", "Q"):
        a, b = got["panels"][k], frozen["panels"][k]
        for key in (
            "records",
            "net_numerators",
            "rank_exact_margin",
            "held_tap_max_error",
        ):
            assert a[key] == b[key]
    np.testing.assert_allclose(
        got["consensus"]["speed_intersections"],
        frozen["consensus"]["speed_intersections"],
        atol=1.0e-11,
        rtol=0,
    )

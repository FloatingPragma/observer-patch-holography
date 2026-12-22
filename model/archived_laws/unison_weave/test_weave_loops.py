"""Regression on the complete two-receiver sample, with independent sign checks."""
import json

import numpy as np

from ..unison_dwell.read import receive
from . import hands, law, loops


def test_including_proper_subpaths():
    report = loops.run()
    saved = json.loads((law.HERE / "loops.json").read_bytes())
    assert report["totals"] == saved["totals"] == dict(
        writes=1175, carried=13261, directed_crossings=16838,
        whole_returns=1, closed_intervals=2)
    found = []
    for trial, archive in zip(report["trials"], saved["trials"], strict=True):
        assert {k: v for k, v in trial.items() if k != "loops"} == {
            k: v for k, v in archive.items() if k != "loops"}
        eligible = trial["eligible_simple_routes_per_write"]
        assert all(len(circuit) % 2 == 0 for circuit in eligible)  # repeated start
        if not trial["loops"]:
            assert not archive["loops"]
            continue
        info, tape, signs, _ = receive(law.HERE / "records" / trial["key"])
        # The separate reader executes all appointments in a global linear extension.
        def selected(carry):
            return {(s.write, s.end): s for s in hands.paths(info, tape, signs, carry)}
        moving, local = selected(True), selected(False)
        for row, ref in zip(trial["loops"], archive["loops"], strict=True):
            route = row["route"]
            i, j = row["closed_indices"]
            assert route[i:j+1] in eligible
            r0, r1, r2, r3, r4 = row["loop_ranks"]
            assert r1 > r3 > r0 > r2 > r4
            found.append((trial["key"], row["write"], route, i, j))
            key = row["write"], route[-1]
            sample = moving[key]
            assert sample.start == route[0] and sample.crossings == len(route)-1
            assert sample.age == row["age"] and len(sample.angles) == row["turns_through_read"]
            assert row["terminal_sign"] == -1
            for k, expected in (("full", hands.probability([sample])),
                                ("reverse", hands.probability([sample], "reverse")),
                                ("stay", hands.probability([local[key]]))):
                np.testing.assert_allclose([row["p_plus"][k], ref["p_plus"][k]],
                                           expected[0], atol=1e-13, rtol=0)
            for k in ("crossing_only", "p_plus"):
                for name, v in row[k].items():
                    np.testing.assert_allclose(v, ref[k][name], atol=1e-12, rtol=0)
            np.testing.assert_allclose(row["crossing_port_z"], ref["crossing_port_z"],
                                       atol=1e-13, rtol=0)
            for k in row.keys() - {"crossing_only", "p_plus", "crossing_port_z"}:
                assert row[k] == ref[k]
    assert found == [
        ("L1-7302", 17, [28, 31, 29, 17, 14, 32, 70, 29], 2, 7),
        ("L2-8303", 226, [240, 168, 180, 260, 104, 240], 0, 5),
    ]

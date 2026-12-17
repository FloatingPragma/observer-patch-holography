"""Observer reconstruction, loss of resolution and two-ended radial control."""

import json
from itertools import product

import numpy as np
import pytest

from . import frames as f
from . import shells
from .export import export
from .records import HERE, tables


def test_all_frames():
    result = f.comparison()
    # Serialize tuples and integer keys exactly as in the exported JSON.
    assert json.loads(json.dumps(result)) == json.loads(
        (HERE / "views.json").read_bytes()
    )
    assert (
        result["origin_count"],
        result["local_inversions"],
        result["checked_counts"],
    ) == (41, 1148, 8036)
    for v in result["views"]:
        assert v["guide_bins"] == 6
        if v["chart"] % 2 == 0:
            assert v["F"] == v["A"] and v["A_bin_on_pair"] == ["1"] * 4
        else:
            assert v["F"] != v["A"] and v["A_bin_on_pair"] == result["tag_at_A"]
    assert result["FA_extra_visits"] == 1
    assert result["radial_check"]["matches"] == 63
    assert result["radial_check"]["shells"]["N"][:3] == [
        8564167,
        -239672234,
        -299705278,
    ]


def test_altered_clock_or_duplicate_name():
    homes, charts = tables()
    for names in ([0], [next(iter(homes))] * 2):
        with pytest.raises(ValueError):
            f.admit(names)
    for (points, anchors), j in product(charts, range(7)):
        local = points - anchors[j]
        versions = abs(local).max(axis=1)
        restored = f.recover(f.coordinates(local, 1), versions + 1, j < 4, 1)
        assert np.all(abs(restored).max(axis=1) != versions)
    assert len(export()["views"]) == 28


def test_radius_requires_registration():
    homes, _ = f.frames()
    path = shells.PATH[:9]
    versions = {s: homes[s]["versions"][0] for s in path}
    r = shells.radii(versions)
    assert [r[h] for h in path] == [4, 3, 2, 1, 0, 1, 2, 3, 4]
    charges = dict(
        zip(path, f.read("row_14/profile.json")["N"]["profile"][:9], strict=True)
    )
    origin = shells.decode(r, charges)
    a, b = path[3:5]
    charges[a], charges[b] = charges[b], charges[a]
    changed = shells.decode(r, charges)
    assert changed[0] < 0 < origin[0] and sum(changed) == sum(origin)
    del charges[a]
    with pytest.raises(ValueError):
        shells.decode(r, charges)

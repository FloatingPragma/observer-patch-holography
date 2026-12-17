"""Independent projection and convex program for the paired regions."""

import json
from collections import Counter
from math import cos, isclose, log, pi, sin

import numpy as np
import pytest
from scipy.optimize import linprog

from . import compare, shells


def receipt():
    return json.loads((compare.HERE / "records.json").read_text())


def test_replay_and_controls():
    data = receipt()
    assert json.loads(json.dumps(compare.screen())) == data
    assert data["archive"] == 340
    assert data["files"]["manifest.json"] == (
        "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    )
    assert len(data["pairs"]) == 294
    for key in ("changes", "own", "joint"):
        for group in data["summary"][key]["growth"]:
            assert sum(group.values()) == 98
            assert "passes growth only" not in group
    for results in data["nested"].values():
        assert results["2"]["all"] == {"zero": 1, "too small": 2}
        assert results["3"]["all"]["passes growth only"] == 1
        assert results["4"]["all"]["passes growth only"] == 53
    # Count the extra fair bit only on transfer. A control instrument can distinguish it.
    coarse = ((3,), (2,))
    larger = ((3,), (1, 1))
    assert isclose(compare.slope(larger) - compare.slope(coarse), log(2))
    assert compare.growth(coarse, larger, compare.F(7, 5)) == "passes growth only"


def test_public_table():
    data = receipt()
    base = compare.HERE.parent
    source = json.loads((base / "consensus/public.json").read_text())
    setup = json.loads((base / "stationarity/ceiling.json").read_text())
    for name, i, j, d, *codes in data["pairs"]:
        assert len(source[i]) == d and len(source[j]) == d - 1
        for region, tag in zip(data["cuts"].values(), codes, strict=True):
            columns = set()
            active = []
            for k, (_, x, y) in enumerate(setup["order"]):
                if x in region or y in region:
                    active.append(k)
                    if name == "joint":
                        columns.update((2 * k, 2 * k + 1))
                    elif name == "own":
                        columns.update(
                            2 * k + t for t, u in enumerate((x, y)) if u in region
                        )
            assert 11 in active
            if name != "changes":
                columns.update(32 + setup["sites"].index(x) for x in region)
            h = 0
            for ix, sign in ((i, 1), (j, -1)):
                field, total = setup["words"][ix]
                table = Counter()
                for line, w, *_ in source[ix].values():
                    seen = (
                        tuple(field[k] for k in active),
                        tuple(line[k] for k in sorted(columns)),
                    )
                    table[seen] += w
                assert sum(table.values()) == total
                # Direct cross entropy difference with the common reference.
                h += sign * sum(w / total * log(w) for w in table.values())
            assert isclose(h, data["signatures"][tag]["slope"], abs_tol=2e-13)


def lap(r, x, k):
    if x >= r:
        return 0.0
    if k == 0:
        return pi * (r * r - x * x) / r
    return 2 * pi * (cos(k * x) - cos(k * r)) / (k * sin(k * r))


def program(radii, s, k):
    grid = [0, *radii[:-1]]
    a = np.array([[lap(r, x, k) for x in grid] for r in radii])
    matrix = np.column_stack((np.vstack((a, -a)), -np.ones(2 * len(s))))
    opt = linprog(
        [0] * len(s) + [1], A_ub=matrix, b_ub=[*s, *(-np.array(s))], method="highs"
    )
    assert opt.success
    return opt.fun


def test_cone_and_threshold():
    data = json.loads((compare.HERE / "shells.json").read_text())
    assert data == shells.audit()
    assert (
        data["zero_profiles"] == 41 and sum(r["count"] for r in data["groups"]) == 294
    )
    assert isclose(data["positive_minimum_error"], 17 * log(4 / 3) / 47)
    for row in data["groups"]:
        for k, field in ((0, "flat_error"), (0.5, "dS_error_at_radius_2")):
            err = program(data["radii"], row["responses"], k)
            assert isclose(err, row[field], abs_tol=1e-10)
        if any(row["responses"]):
            assert row["endpoint_or_sign_lower_bound"] >= 17 * log(4 / 3) / 47 - 1e-14


@pytest.mark.parametrize("k", [0, 0.25, 0.8])
def test_recover_positive_and_fail_bent(k):
    rs = [0.75, 1.05, 1.2, 1.6]
    weights = [0.2, 0.3, 0.1, 0.4]
    s = [
        sum(w * lap(r, x, k) for x, w in zip([0, *rs[:-1]], weights, strict=True))
        for r in rs
    ]
    e, _, recovered = shells.fit(rs, s, k)
    assert e < 1e-12
    assert np.max(abs(np.array(recovered) - weights)) < 1e-12
    assert shells.fit(rs, [0, 0, 0, 0.1], k)[0] < 1e-12
    x, b = shells.transform(rs, k)
    y = [x[1], 4 * x[2], 4 * x[3], 4 * x[4]]
    bent = [v / t for v, t in zip(y, b[1:], strict=True)]
    assert shells.fit(rs, bent, k)[0] > 0.1


def test_same_energy_two_radii():
    r, t = 1.2, 1.6
    for s in (log(2), log(3 / 2), log(4 / 3)):
        energy, moment = compare.source_moments(r, t, s, s)
        assert isclose(energy, s / (pi * (r + t)))
        assert isclose(moment, -r * t * energy)
    m, v = 0.125, 0.1
    a, b = m * lap(r, v, 0), m * lap(t, v, 0)
    assert np.allclose(compare.source_moments(r, t, a, b), (m, m * v * v))

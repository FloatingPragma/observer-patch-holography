"""Rebuild the comparisons from delivered records, including every failed send."""

import json
import numpy as np
import pytest
from ..echo.test_echo import compare
from . import read, runs


@pytest.fixture(scope="module")
def table():
    r = read.report()
    compare(r, json.loads((runs.HERE / "read.json").read_bytes()))
    assert (r["runs"], r["writes"], r["score"]) == (
        40,
        466,
        {"open": 40, "blocked": 40},
    )
    assert max(r["error"].values()) < 1e-11
    assert max(r["joint"][k] for k in ("rate", "close")) < 1e-11
    b = np.array(r["joint"]["B"])
    assert np.all(np.sum(abs(b), axis=1) <= 1)
    return r["cases"]


def test_path_and_launch(table):
    for name, mode, bits, g, receivers in runs.cases():
        row = table[name]
        want = np.zeros(30, int)
        for j, p in enumerate(runs.ROUTES[mode]):
            r = row["readings"][j]
            assert r["bit"] == g * bits[j]
            if not g:
                assert (r["near"], r["lag"]) == (1, 3)
                # The joint pulse has an interaction term. Compare the
                # single-launch amplitude only with the other transmitter off.
                measured = abs(r["shift"][3])
                if not bits[1 - j]:
                    assert abs(measured - 0.004723369306) < 1e-11
                else:
                    residual = 0.004723369306 - measured
                    lower, upper = (2e-9, 3e-9) if mode == "two" else (1.2e-5, 1.3e-5)
                    assert lower < residual < upper
            if not bits[j]:
                continue
            end = receivers[j] and (mode == "radar" or not bits[1 - j])
            n = (5 if end else 4) if g else 1
            for a, b in zip(p[:n], p[1 : n + 1], strict=True):
                e = runs.edge(a, b)
                # Oriented gain counts units received by the lower endpoint.
                want[e] = (1 if a < b else -1) * (1 - 2 * j)
        np.testing.assert_array_equal(row["gain"], want)


def test_reception_and_cancellation(table):
    for k, codes in (
        ("11111", (30, 50)),
        ("00111", (70, 10)),
        ("01111", (40, 22)),
        ("10111", (58, 40)),
    ):
        assert tuple(r["code"] for r in table["two-" + k]["readings"]) == codes
    for j in (0, 1):
        for g, end, delay in ((0, 1, 3), (1, 0, 1), (1, 1, 0)):
            for other in (0, 1):
                k = read.key("radar", (1 - j, j), g, (end, other)[:: 1 - 2 * j])
                r = table[k]["readings"][j]
                assert r["lag"] == delay
                assert abs(r["shift"][delay]) == pytest.approx(
                    {0: 1, 1: 0.13285381, 3: 0.00472337}[delay], abs=1e-8
                )
                if g:
                    assert r["code"] == ((30, 28), (50, 52))[j][end]


def test_commitments_and_locations():
    cases = json.loads(runs.BOOK.read_bytes())["cases"]
    for mode in runs.ROUTES:
        starts = set()
        for name, row in cases.items():
            if name.startswith(mode):
                starts.add(tuple(row["live"][0]))
                assert len(row["seals"]) == 20
        assert len(starts) == 1
    for k, (i, t, _) in runs.load():
        for path in runs.ROUTES[k.split("-")[0]]:
            for a, b, c in zip(path, path[1:], path[2:]):
                slots = list(t["lab"][1, b])
                assert slots.index(a) < slots.index(c)
            assert set(i["faces"][path[0]]).isdisjoint(i["faces"][path[-1]])
    with pytest.raises(ValueError):
        read.local(81, 0)

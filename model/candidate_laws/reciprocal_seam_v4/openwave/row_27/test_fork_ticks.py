"""Independent full material evolution, inversion stability and a blind delay control."""

from itertools import product
import json
from math import ulp
import numpy as np
import pytest
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from ... import dynamics
from . import fork_ticks as f


def test_all_coherent_launches_with_two_exceptional_colours():
    ids, _ = f.registration()
    letters = dict(zip("ABCDEFGHI", (1, 1, 5, 0, 4, 1, 1, 2, 2), strict=True))
    links = [
        (ids[a], ids[b]) for a, b in ("CB", "CD", "DE", "GI", "DG", "GH", "BF", "BA")
    ]
    for j in (-1, 0, 1):
        sec = dynamics.Sector(
            links,
            {ids[x]: y for x, y in letters.items()},
            [-3, 0, 0, -1 + j, 0, 2 - j, -1, -1],
        )
        assert sec.layers == ((0, 3), (1, 6), (2, 7), (4,), (5,))
        assert dict(zip(sec.owners, sec.exterior, strict=True)) == {
            ids[x]: {"H": 3 - j, "I": j}.get(x, 0) for x in letters
        }
        w = np.array(sec.words)
        masks = {x: w[:, sec.owners.index(ids[x])] for x in letters}
        launch = np.flatnonzero(
            (masks["C"] == 5) & (masks["D"] == 0) & (masks["E"] == 4)
        )
        assert len(launch) == 15
        t = np.zeros((len(w), len(launch)), complex)
        t[launch] = np.eye(len(launch))

        def check(t, station, p):
            u = t[masks[station] == 4]
            np.testing.assert_allclose(
                u.conj().T @ u, p * np.eye(len(launch)), atol=8e-14, rtol=0
            )

        d3, d4, g4, g5, g6 = f.trials(j)
        for k in range(1, 7):
            live = sec.layers[(k - 1) % 5]
            h = diags(sec.electric + len(live) * dynamics.RATE, format="csr")
            for link in live:
                h -= csr_matrix(
                    (
                        np.full(len(w), dynamics.RATE),
                        (np.arange(len(w)), sec.swaps[link]),
                    ),
                    shape=h.shape,
                )
            t = expm_multiply(-1j * h, t)
            if k == 3:
                check(t, "D", d3)
            if k == 4:
                check(t, "D", d4)
            if k >= 4:
                check(t, "G", (g4, g5, g6)[k - 4])
            check(t, "H", g4 - g5 if k >= 5 else 0)
            check(t, "I", g5 - g6 if k >= 6 else 0)


def test_rates_and_loop_alias():
    actual, saved = f.report(), json.loads(f.OUT.read_bytes())
    for j in ("-1", "0", "1"):
        # D3 and G4 can straddle a rounding midpoint at 14 decimal places.
        np.testing.assert_allclose(
            actual["settings"][j].pop("E_frequencies"),
            saved["settings"][j].pop("E_frequencies"),
            rtol=0,
            atol=1.01e-14,
        )
    assert actual == saved
    r = 1 - f.move(5) / f.move(3)
    assert 0 < r < 0.00012
    assert abs((1 - r) * f.move(3) - f.move(5)) < 1e-15
    assert f.move(1) == f.move(-1)
    for j in (-1, 0, 1):
        d3, d4, g4, g5, g6 = f.trials(j)
        # Unknown positive gain per station.
        x, y, z = 0.7 * g4, 0.7 * g5, 0.7 * g6
        estimate, t = f.invert(1 - y / x, 1 - z / y)
        assert abs(estimate - j) < 1e-9
        assert abs(f.move(1, t) - (1 - 0.8 * d4 / (0.8 * d3))) < 1e-12
        for t, s in product((0.95, 1, 1.05), (-1, 1)):
            h = f.move(5 - 2 * j, t) + s * 5e-6
            assert abs(f.duration(h, 5 - 2 * j) - t) < 7e-6


def test_loop_endpoint_roundoff():
    for j in (-1, 1):
        h, i = f.move(5 - 2 * j), f.move(-1 + 2 * j)
        pilot, t = f.invert(h, i - j * 8 * ulp(1.0))
        assert abs(pilot - j) < 1e-9 and abs(t - 1) < 1e-12
        with pytest.raises(ValueError, match="no joint solution"):
            f.invert(h, i - j * 1e-11)

"""Independent replacement and terminal single-holder colour tomography."""

from fractions import Fraction as F
import json
import numpy as np

from . import steady_light as s
from ..row_26 import one_visit


def channels(table, norm):
    # Propagate the three inserted basis kets as separate columns.
    x = s.columns(table) / np.sqrt(norm)
    y = np.einsum("abcdefk,ji->abcjefkdi", x, np.eye(3))
    out = []
    for t in range(6):
        for j in range(1 - t % 2, 5, 2):
            y = (y + 1j * y.swapaxes(j, j + 1)) / (1 + 1j)
        seen = []
        for i in (1, 0):
            m = np.moveaxis(y, i, 0).reshape(3, -1, 3)
            seen.append(np.einsum("aki,bkj->abij", m, m.conj()))
        out.append(seen)
    return np.array(out)


def test_complete_channels():
    data = json.loads(s.OUT.read_bytes())
    assert data == s.receipt()
    eye = np.eye(3)
    ident = np.einsum("ai,bj->abij", eye, eye)
    flat = np.einsum("ab,ij->abij", eye, eye) / 3
    u, z, d = [channels(*pair) for pair in s.stock.ensembles()]
    for k, rows in (data["by_p"] | {"marked": data["marked"]}).items():
        result = (
            (5 * u + 12 * d) / 17 if k == "marked" else z + 5 * float(F(k)) * (u - z)
        )
        c = np.array([[float(F(v)) for v in row] for row in rows])
        np.testing.assert_allclose(
            result,
            flat + c[:, :, None, None, None, None] * (ident - flat),
            atol=1e-13,
            rtol=0,
        )
        # The ordinary twelve rays all give the predicted pass rate.
        for basis in one_visit.bases():
            for v in basis.T:
                p = np.outer(v, v.conj())
                hits = np.einsum("ba,tkabij,ij->tk", p, result, p)
                np.testing.assert_allclose(hits, (1 + 2 * c) / 3, atol=1e-13, rtol=0)


def test_held_stops_and_dephased_control():
    a, b, marked = s.experiment()
    assert (a[2, 0], b[2, 0], a[3, 1], b[3, 1]) == (
        F(-3, 64),
        F(39, 64),
        F(-1, 64),
        F(15, 64),
    )
    assert 5 * a[2, 0] - 13 * a[3, 1] == F(-1, 32) and 5 * b[2, 0] == 13 * b[3, 1]
    assert 5 * marked[2, 0] - 13 * marked[3, 1] + F(1, 32) == F(-21, 136)
    for p, slot, elapsed, value in [
        (F(1, 13), 0, 4, F(-1, 416)),
        (F(1, 15), 1, 6, F(-179, 40960)),
    ]:
        signal = (a + b * p)[:, slot]
        assert all(v == 0 for v in signal[: elapsed - 1])
        assert signal[elapsed - 1] == value
    for p, sgn in [(F(1, 17), -1), (F(1, 9), 1)]:
        for t, slot in ((2, 0), (3, 1)):
            assert sgn * (a[t, slot] + p * b[t, slot]) > (3 + abs(b[t, slot])) * F(
                4, 10000
            )


def test_all_three_diameters_both_directions():
    runs = s.mirrors()
    coefficients = {
        1: (F(1, 2), 0),
        3: (F(17, 64), F(3, 64)),
        5: (F(495, 2048), F(-75, 2048)),
    }
    for key, row in runs.items():
        i, j = map(int, key)
        n = abs(i - j)
        assert j == 5 - i and len(row["visits"]) == n
        assert row["visits"][0] == ("A" if min(i, j) % 2 else "B")
        a, b = coefficients[n]
        assert list(map(F, row["intercept"])) == [0] * (n - 1) + [a]
        assert list(map(F, row["slope_per_p"])) == [0] * (n - 1) + [b]
        assert min(a + b * p for p in (F(1, 17), F(1, 9))) > F(23, 100)
    # The two B starts alone demand disjoint ranges of (flight+delay)/tick.
    assert min(len(runs[k]["visits"]) for k in ("05", "50")) - 1 > max(
        len(runs[k]["visits"]) for k in ("23", "32")
    )


def test_ordinary_B_starts():
    rows = json.loads(s.OUT.read_bytes())["ordinary_B_start_by_site"]
    for pair, record in rows.items():
        i, j = map(int, pair)
        n = abs(i - j)
        assert record["visits"] == "BABA"[:n] and i + j != 5
        a, b = {"03": (F(17, 64), F(3, 64)), "30": (F(7, 32), F(9, 32))}.get(
            pair, (F(1, 2), 0) if n == 1 else (F(291, 1024), F(-207, 1024))
        )
        assert list(map(F, record["intercept"])) == [0] * (n - 1) + [a]
        assert list(map(F, record["slope_per_p"])) == [0] * (n - 1) + [b]
        assert min(a + b * p for p in (F(1, 17), F(1, 9))) > F(23, 100)
    times = {k: len(r["visits"]) for k, r in rows.items()}
    assert times["01"] < times["51"] and times["04"] > times["54"]

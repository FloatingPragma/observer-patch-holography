"""Fast checks of the registration, primary, sector, prices and terminal comparison."""

import json
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ....reciprocal_seam_v4.openwave.row_13 import steady_bridge as split
from ... import dynamics as v
from ..baryons import guide
from . import embedding as e
from . import lines

BANK = json.loads(Path(lines.__file__).with_suffix(".json").read_bytes())


def calibration(name):
    raw = Path(split.__file__).with_name(name + ".json").read_bytes()
    assert sha256(raw).hexdigest() == BANK["calibration"][name]
    return json.loads(raw)


def test_identification_and_primary():
    route = e.chart()
    links, *_ = guide.registration()
    assert tuple(route["holders"]) == guide.PATH
    assert {(i, i + 1): p for i, p in enumerate(route["priorities"])} | {
        (1, 6): 34
    } == links
    old = calibration("steady_floor")
    assert all(BANK[k] == x for k, x in route.items())
    assert all(old[k] == route[k] for k in ("holders", "priorities", "layers"))
    assert old["manifest"] != route["manifest"]
    assert lines.solve.s.G == e.release.RATE
    assert list(map(list, lines.solve.s.LAYERS)) == route["layers"]
    g = split.s.Guide()
    frame = e.embedding(g)
    # A concrete neutral 6+4 division, complete colour tensor, field and tape.
    order = sorted(range(9), key=route["priorities"].__getitem__)
    idx = [sorted(guide.PATH).index(x) for x in guide.PATH]
    edges = [(idx[k], idx[k + 1]) for k in order]
    rival = calibration("steady_end")["rival"]
    launch = {}
    for colours, amp in zip(
        sorted(set(permutations((1, 1, 2, 2, 3, 3)))), frame @ g.det, strict=True
    ):
        if abs(amp) < 1e-12:
            continue
        letters = iter(colours)
        w = tuple(next(letters) if x == 1 else x for x in rival)
        links = np.cumsum([v.Q[a] for a in w])[order]
        w = tuple(w[idx.index(k)] for k in range(10))
        (key,) = v.launch(w, links)
        launch[key] = amp
    assert len(launch) == 36
    assert abs(sum(abs(a) ** 2 for a in launch.values()) - 1) < 1e-13
    out = launch
    for k, (i, j) in enumerate(edges):
        out = v.visit(out, (i, j, k))
    tape = tuple((i, j, 1, 1, None) for i, j in edges)
    assert out == {(w, f, tape): a for (w, f, _), a in launch.items()}
    # One vacancy activates the recorded v5 branch.
    tie = v.primary([1, 0], [(0, 1)], [0])
    assert len({tape for _, _, tape in tie}) == 2
    np.testing.assert_allclose(
        [abs(z) ** 2 for z in tie.values()], 0.5, rtol=0, atol=1e-14
    )


def matrix(values):
    p = np.asarray(values) / BANK["unit"]
    h = np.diag(p[:4]).astype(complex)
    for (i, j), (x, y) in zip(
        combinations(range(4), 2), p[4:].reshape(-1, 2), strict=True
    ):
        m = (p[i] + p[j]) / 2
        h[i, j] = x - m - 1j * (y - m)
        h[j, i] = h[i, j].conjugate()
    return h


def test_four_at_all_offsets():
    floor = calibration("steady_floor")
    assert len(BANK["stops"]) == 4
    # 10^-5 effect allowance plus rounding of the 16 frequencies.
    for i, row in enumerate(BANK["stops"]):
        for name, lower in {"even": 0.598, "adjacent": 0.107, "same": 0.081}.items():
            assert np.linalg.eigvalsh(matrix(row[name]))[0] > lower + 1.01e-5
        h = matrix(row["split"])
        assert np.linalg.eigvalsh(h)[-1] < 0.0262 - 1.01e-5
        np.testing.assert_allclose(
            h.diagonal(),
            np.array(floor["determinant"][i][:4]) / floor["unit"],
            rtol=0,
            atol=1e-8,
        )


def test_two_different_floors():
    base = calibration("steady_bridge")
    cuts = []
    for n, row in enumerate(base["divisions"], 4):
        halves = [split.half(n, 0), split.half(10 - n, n)]
        f = [np.linalg.eigvalsh(a)[0] for _, a, _ in halves]
        np.testing.assert_allclose(
            f, np.array(row["minima"]) / base["unit"], rtol=0, atol=1e-9
        )
        cuts.append(sum(f))
    np.testing.assert_allclose(cuts, [4.284052, 4.105034, 4.284052], rtol=0, atol=1e-6)
    a, b = split.CASES
    differences = [
        (row["mean"][a] - row["mean"][b]) * 32 / base["unit"]
        for row in base["divisions"][:2]
    ]
    assert differences[0] < -0.54 and differences[1] > 0.14
    floor = calibration("steady_floor")
    p = np.asarray(floor["duration"]) / floor["unit"]
    np.testing.assert_allclose(
        np.array(BANK["price"]) / BANK["unit"], p[:4], rtol=0, atol=1e-8
    )
    assert p[3] + 1e-4 < min(cuts) - 0.20 - 2e-6
    assert p[4] - 1e-4 > min(cuts) + 0.01 + 2e-6
    for row in floor["determinant"]:
        r = np.array(row) / floor["unit"] + 5e-6
        assert 4.55 - (4.55 - p + 1e-4) @ r > 4.42


def test_last_two_homes():
    controls = calibration("steady_end")
    assert len(controls["limits"]) == 12
    assert max(t["neutral"] for t in controls["limits"]) + 1e-5 < 0.061
    # Replay the sharp counterexample twelve counts earlier with the full layer sum.
    g = split.s.Guide()
    w = g.data[0]
    index = np.flatnonzero((w == controls["rival"]).all(1)).item()
    x = np.zeros((len(w), 5), complex)
    x[index] = g.det
    x = x.ravel()
    for k in range(1, 13):
        x = expm_multiply(-1j * g.generator(BANK["layers"][k % 4]), x)
    y = x.reshape(-1, 5)[(w[:, -2:] == 1).all(1)]
    p = np.linalg.norm(y @ (np.eye(5) + g.signs[-1]) / 2) ** 2 / 2
    assert abs(p - controls["earlier"] / controls["unit"]) < 1e-9
    values = np.linalg.eigvalsh(matrix(BANK["stops"][1]["same"]))
    assert values[0] + 1e-4 < 0.1645 < p < values[-1] - 1e-4


def test_stationary_mean_without_exact_band_selection():
    # A binary question on independent stopped copies can estimate the mean
    # without a line detector, even on the full signed space.
    assert 1.6e-7 * (1 - 2 * 0.005) > 1.58e-7
    assert 6300 * 21 * (2 / (40_000_000 * 1.58e-7)) ** 21 < 5e-6
    floor = calibration("steady_floor")
    f = np.asarray(floor["duration"]) / floor["unit"] - 1e-4
    assert (3.039 - f[0]) / (f[2] - f[0]) < 0.04
    assert (3.069 - f[0]) / (f[2] - f[0]) < 0.075
    # Use the sharper restrictions on the first two columns. A "same" hit has
    # operator cap 1/2 on the entire signed sector by the integer colour identity.
    for row in BANK["stops"]:
        for name, lower in {"even": 0.785, "adjacent": 0.167, "same": 0.1562}.items():
            assert np.linalg.eigvalsh(matrix(row[name])[:2, :2])[0] > lower + 1.01e-5
        assert np.linalg.eigvalsh(matrix(row["split"])[:2, :2])[-1] < 0.0222 - 1.01e-5

    def lower(p, r, cap=1.0):
        root = np.sqrt(p * (1 - r)) - np.sqrt((cap - p) * r)
        assert root > 0
        return root**2

    assert lower(0.785, 0.04) > 0.601
    assert lower(0.167, 0.04) > 0.047
    assert lower(0.1562, 0.04, 0.5) > 0.072
    assert 1 - lower(1 - 0.0222, 0.04) < 0.119
    assert lower(0.785, 0.075) > 0.525
    assert 1 - lower(1 - 0.0222, 0.075) < 0.172

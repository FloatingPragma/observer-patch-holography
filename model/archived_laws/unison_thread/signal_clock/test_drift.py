"""Direct station probabilities, separate preparation audits and a spectral check."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import erf, erfinv

from ...chime import memory, ports, sphere
from ...unison_spindle import law as spindle
from ...unison_weave import law as weave
from . import drift, drift_run

HERE = Path(__file__).parent
VIEW = HERE / "drift_view"
ROUTES = ((1035, 1033, 1038), (1206, 1212, 1215))
KEYS = [str(i) for i in range(1763001, 1763081)]


def geometry():
    faces = sphere.sphere(3).tolist()
    vertices, _, slots, _ = memory.chart(dict(faces=faces))
    nbr = np.array(sphere.adjacency(faces))
    ids = np.full((1280, 1280), -1)
    ids[np.arange(1280)[:, None], nbr] = slots
    assert (ids == ids.T).all() and ids[1033, 1038] == 328 and ids[1212, 1215] == 1914
    colours = weave.colours(3)[vertices]
    return ids, weave.FACE[(colours[:, 0] ^ colours[:, 1]) - 1]


def window(data, h):
    return {k: data[f"{h}_{k}"] for k in ("lab", "word", "other", "lo", "hi", "sign")}


def forecast(h, lab, lo, hi, ids, port):
    """The detector's own ordered opening pairs through the read, with no sign input."""
    psi = weave.PLUS.copy()
    angles = np.sign(lab - h) * (lo - hi) / np.sqrt(12)
    for peers, row in zip(lab, angles, strict=True):
        psi = spindle.STEP @ psi
        for peer, angle in zip(peers, row, strict=True):
            psi = ports.pulse(port[ids[h, peer]], angle) @ psi
    return abs(np.vdot(weave.TEST[h % 2], psi)) ** 2, abs(angles).sum()


def test_station_forecasts():
    records = json.loads((HERE / "drift.json").read_bytes())["rows"]
    ids, port = geometry()
    assert set(records) == set(KEYS)
    for key in KEYS:
        with np.load(VIEW / (key + ".npz")) as data:
            for h, result in zip((1038, 1215), records[key], strict=True):
                word = data[f"{h}_word"][:, 2]
                changed = (word // 27 != word // 3 % 3).any(1)
                (t,) = np.flatnonzero(changed)
                n = t + 1
                own = [data[f"{h}_{name}"][:n, 2] for name in ("lab", "lo", "hi")]
                p, radius = forecast(h, *own, ids, port)
                assert result["home"] == h and result["n"] == n
                assert abs(p - result["p"]) < 1e-11
                assert abs(radius - result["radius"]) < 1e-13
                assert data[f"{h}_sign"][t, 2] == result["sign"]


def audit_path(p, sites, send, q, count):
    reserve, middle, h = sites
    lab, word = p["lab"], p["word"].astype(int)
    assert word.shape == lab.shape == (count, 3, 3)
    low = np.array(sites)[:, None] < lab
    a, b, c, d = [word // k % 3 for k in (27, 9, 3, 1)]
    assert word.max() <= 80 and (p["lo"] != p["hi"]).all()
    assert np.array_equal(p["other"], 27 * b + 9 * a + 3 * d + c)
    assert np.array_equal(c, (a + b + (low == (p["lo"] > p["hi"]))) // 2)
    assert np.array_equal(c + d, a + b)
    assert np.array_equal(a[0, :, 0], [1 - q, 1, 1 + q])
    assert np.array_equal(a[:, :, 1:], c[:, :, :-1])
    assert np.array_equal(a[1:, :, 0], c[:-1, :, -1])
    outside = ~np.isin(lab, sites)
    assert (b[outside] == 1).all() and (d[outside] == 1).all()
    for i, j in ((0, 1), (1, 2)):
        left, right = lab[:, i] == sites[j], lab[:, j] == sites[i]
        assert np.array_equal(word[:, i][left], p["other"][:, j][right])
        for name in ("lo", "hi"):
            assert np.array_equal(p[name][:, i][left], p[name][:, j][right])
    # A meeting before the reserve's send postpones cancellation one write.
    sequence = lab[send - 1, 1].tolist()
    n = send + int(sequence.index(h) < sequence.index(reserve))
    changes = {
        (t + 1, sites[i], lab[t, i, k]): c[t, i, k] - a[t, i, k]
        for t, i, k in np.argwhere(a != c)
    }
    assert changes == {
        (send, reserve, middle): q,
        (send, middle, reserve): -q,
        (n, h, middle): -q,
        (n, middle, h): q,
    }
    assert not (((a[:, 2] + b[:, 2]) % 2 == 1) & (a[:, 2] != c[:, 2])).any()
    assert np.array_equal(abs(p["sign"]), (a != c).any(2) & (c[:, :, -1] == 1))
    assert np.flatnonzero(p["sign"][:, 2]).tolist() == [n - 1]
    return n


def audit_draws(seed, paths, ids, charges):
    """Integrity only. Regenerate scheduled raw offer draws separately from scoring."""
    rng = np.random.default_rng(seed)
    rng.integers(7, size=1280)
    ballot = rng.permutation(1280)
    count = len(paths[0]["lab"])
    raw = np.empty((count, 2, 1920))
    for row in raw:
        row[:] = rng.standard_normal(row.shape)
        rng.standard_normal((642, 4))
        rng.standard_normal(1920)
    for send, (sites, p, q) in enumerate(zip(ROUTES, paths, charges, strict=True), 191):
        r, m, h = sites
        lab = p["lab"]
        u = np.array(sites)[:, None]
        edge = ids[u, lab]
        assert (edge >= 0).all() and (
            np.diff(np.sort(edge, axis=-1), axis=-1) > 0
        ).all()
        assert (np.diff(ballot[lab[0]], axis=-1) < 0).all()
        a, b = [
            row[np.arange(count)[:, None, None], edge] for row in raw.transpose(1, 0, 2)
        ]
        np.testing.assert_allclose(
            (p["lo"] + p["hi"])[0], np.sqrt(6) * (a + b)[0], atol=1e-13, rtol=0
        )
        expected = np.sign(lab - u) * (a - b) / np.sqrt(2)
        quiet = (lab == h) | (u == h)
        # Independent centred Gaussian quantile map on [-1e-7,1e-7].
        expected[quiet] = np.sqrt(2) * erfinv(
            erf(expected[quiet] / np.sqrt(2)) * erf(1e-7 / np.sqrt(2))
        )
        t = np.arange(1, count + 1)[:, None, None]
        for site, sign, when in (
            (h, q, quiet & (t <= send + 1)),
            (r, -q, (t < send) | ((t == send) & (u != m) & (lab != m))),
            (m, -q, ((t == send) | (t == send + 1)) & ~quiet),
        ):
            fix = ((u == site) | (lab == site)) & when
            expected[fix] = np.where((lab == site)[fix], -sign, sign) * abs(
                expected[fix]
            )
        actual = np.sign(lab - u) * (p["lo"] - p["hi"]) / np.sqrt(12)
        assert np.max(abs(actual[quiet])) <= 1e-7
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)


def test_preparations():
    ids, _ = geometry()
    meta = json.loads((VIEW / "manifest.json").read_bytes())
    assert set(meta["cases"]) == set(drift_run.BOOK) == set(KEYS)
    for key, path in (("plan", "DRIFT_PLAN.md"), ("station", "STATION_PLAN.md")):
        assert meta[key] == sha256((HERE / path).read_bytes()).hexdigest()
    for i, key in enumerate(KEYS):
        charges = ((-1, -1), (-1, 1), (1, -1), (1, 1))[i % 4]
        case = meta["cases"][key]
        assert tuple(case["setting"]) == drift_run.BOOK[key] == (int(key), *charges)
        file = VIEW / (key + ".npz")
        assert case["file"] == sha256(file.read_bytes()).hexdigest()
        assert case["strict"] == 2
        assert [s["receiver"] for s in case["seals"]] == [0, 1279, 1038, 1215]
        assert len({s["active_sha256"] for s in case["seals"]}) == 1
        assert all(s["last_repair"] == case["writes"] for s in case["seals"])
        with np.load(file) as data:
            paths = [window(data, sites[-1]) for sites in ROUTES]
        n = [
            audit_path(p, sites, send, q, case["writes"])
            for send, (sites, p, q) in enumerate(
                zip(ROUTES, paths, charges, strict=True), 191
            )
        ]
        assert max(n) == case["writes"]
        audit_draws(int(key), paths, ids, charges)


def test_joint_envelope():
    """Rebuild the joint bound by diagonalizing the native five-level generator.
    One common grid index i fixes B's offset at D's offset minus one.
    """
    saved = json.loads((HERE / "drift.json").read_bytes())
    fresh = drift.report(VIEW)
    assert saved["manifest"] == fresh["manifest"]
    eigen, basis = np.linalg.eigh(spindle.G)
    assert 2 * spindle.THETA * max(abs(eigen)) < 3
    grid = np.r_[(np.arange(10000) + 0.5) / 10000, 0.0, 1.0]
    pads = np.r_[np.full(10000, 3 / 20000), 0.0, 0.0]
    joint = np.zeros_like(grid)
    uniform = np.zeros_like(grid)
    for j, h in enumerate((1038, 1215)):
        # The amplitudes use the detector basis and its own free evolution.
        coeff = (weave.TEST[h % 2].conj() @ basis) * (basis.conj().T @ weave.PLUS)

        def fringe(t):
            return (
                abs((np.exp(-1j * spindle.THETA * np.outer(t, eigen)) * coeff).sum(1))
                ** 2
            )

        lower = np.zeros_like(grid)
        rival = {n: fringe(grid + n + j - 1) for n in (191 + j, 192 + j)}
        for key in KEYS:
            row = saved["rows"][key][j]
            sign, n, p = row["sign"], row["n"], row["p"]
            y = (1 - sign) / 2
            eps = row["radius"] + 1e-8
            upper = np.minimum(y + sign * rival[n] + eps + pads, 1)
            lower += np.log((y + sign * p - 1e-8) / upper)
            uniform += np.log((y + sign * fringe(n)[0] - eps) / upper)
        assert abs(lower[:-2].min() - saved["scores"][str(h)]["lower_log_lr"]) < 1e-9
        joint += lower
    best = joint[:-2].argmin()
    for source in (fresh, saved):
        scores = source["scores"]["joint"]
        assert abs(scores["lower_log_lr"] - joint[best]) < 1e-9
        assert abs(scores["uniform_pulse_lower"] - uniform[:-2].min()) < 1e-9
        np.testing.assert_allclose(scores["endpoints"], joint[-2:], atol=1e-9, rtol=0)
        assert (
            scores["leading_cell_B"][0] < grid[best] - 1 < scores["leading_cell_B"][1]
        )

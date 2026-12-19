"""Independent checks of the 32 fixed station preparations and their delivered signs."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...chime import memory, ports, sphere
from ...unison_spindle import law as spindle
from ...unison_weave import law as weave
from . import station, station_run

HERE = Path(__file__).parent
VIEW = HERE / "station_view"
TRIALS = [(1026, 1038, 1033), (1035, 1033, 1038)]
NAMES = ("ordinary", "rival", "flat")


def chart():
    faces = sphere.sphere(3).tolist()
    edges, _, slots, _ = memory.chart({"faces": faces})
    neighbours = np.array(sphere.adjacency(faces))
    colours = weave.colours(3)
    port = weave.FACE[(colours[edges[:, 0]] ^ colours[edges[:, 1]]) - 1]
    return neighbours, slots, port


def turns():
    witness = json.loads((HERE / "retime.json").read_bytes())
    scale = np.ones((163, 3))
    assert (witness["first"], witness["last"]) == (131, 161)
    scale[130:161, 1] += np.array(witness["center_numerators"]) / witness["denominator"]
    scale[17:, 2] = 170 / 171
    assert scale.min() > 0
    return expm(-1j * spindle.THETA * scale[:, :, None, None] * spindle.G)


def slots_and_words(p, sites, q, geometry):
    lab, w = p["lab"], p["word"].astype(int)
    n = len(lab)
    assert n in (162, 163) and w.shape == lab.shape == (n, 3, 3)
    nbr, edges, _ = geometry
    hits = nbr[list(sites), None, :] == lab[..., None]
    assert (hits.sum(axis=-1) == 1).all() and (hits.sum(axis=-2) == 1).all()
    ids = edges[np.array(sites)[:, None], hits.argmax(axis=-1)]
    low = np.array(sites)[:, None] < lab
    win = low == (p["lo"] > p["hi"])
    x, y, u, v = [w // k % 3 for k in (27, 9, 3, 1)]
    assert w.max() <= 80 and (p["lo"] != p["hi"]).all()
    assert np.array_equal(p["other"], 27 * y + 9 * x + 3 * v + u)
    assert np.array_equal(u, (x + y + win) // 2)
    assert np.array_equal(u + v, x + y)
    assert np.array_equal(x[0, :, 0], [1 - q, 1, 1 + q])
    assert np.array_equal(x[:, :, 1:], u[:, :, :-1])
    assert np.array_equal(x[1:, :, 0], u[:-1, :, -1])
    # Both ends of an internal comparison occur in these same windows.
    for a, b in [(0, 1), (1, 2)]:
        left, right = lab[:, a] == sites[b], lab[:, b] == sites[a]
        assert np.array_equal(w[:, a][left], p["other"][:, b][right])
        for col in ("lo", "hi"):
            assert np.array_equal(p[col][:, a][left], p[col][:, b][right])
    outside = ~np.isin(lab, sites)
    assert (y[outside] == 1).all() and (v[outside] == 1).all()
    changed = u != x
    assert not changed[:161].any() and changed.sum() == 4
    assert (lab[161, 0][changed[161, 0]] == [sites[1]]).all()
    assert changed[161, 0].sum() == 1
    assert not changed[:-1, 2].any()
    assert lab[-1, 2][changed[-1, 2]].tolist() == [sites[1]]
    assert (u[-1, :, -1] == 1).all()
    assert not (changed[:, 2] & ((x[:, 2] + y[:, 2]) % 2 == 1)).any()
    assert np.array_equal(changed.any(2) & (u[:, :, -1] == 1), abs(p["sign"]))
    return ids, np.where(low, 1, -1) * (p["lo"] - p["hi"]) / np.sqrt(12)


def check_offer_draws(p, seed, sites, q, ids, angles):
    """Audit raw magnitudes and the prescribed holds independently of the forecast."""
    rng = np.random.default_rng(seed)
    rng.integers(7, size=1280)
    ballot = rng.permutation(1280)
    assert (np.diff(ballot[p["lab"][0]], axis=-1) < 0).all()
    expected = []
    for t, row in enumerate(ids, 1):
        raw = rng.standard_normal((2, 1920))[:, row]
        if t == 1:
            np.testing.assert_allclose(
                p["lo"][0] + p["hi"][0], np.sqrt(6) * raw.sum(0), atol=1e-13
            )
        expected.append(abs(raw[0] - raw[1]) / np.sqrt(2))
        rng.standard_normal((642, 4))
        rng.standard_normal(1920)
    np.testing.assert_allclose(abs(angles), expected, atol=1e-12, rtol=0)
    assert (q * angles[:, 2] > 0).all() and (q * angles[:161, 0] < 0).all()
    assert np.array_equal(q * angles[161, 0] > 0, p["lab"][161, 0] == sites[1])
    assert (q * angles[161:, 1] < 0).all()


def audit_sign_draw(seed, sites, signs, ordinary):
    """After scoring only. All other homes remain singles, so each active
    draw belongs to this path. The sign stream follows increasing home ID.
    """
    mask = signs[:, np.argsort(sites)] != 0
    draws = np.random.default_rng([seed, 638]).random(mask.sum())
    j = mask[:-1].sum() + (signs[-1, np.array(sites) < sites[-1]] != 0).sum()
    assert signs[-1, 2] == (1 if draws[j] < ordinary else -1)


def probabilities(h, labels, lo, hi, geometry, rotations):
    """Only the detector's own chronological openings enter the five-level hand."""
    neighbours, edges, port = geometry
    ids = edges[h, (labels[..., None] == neighbours[h]).argmax(axis=-1)]
    angles = np.sign(labels - h) * (lo - hi) / np.sqrt(12)
    states = np.tile(weave.PLUS, (3, 1))
    for t, row in enumerate(ids):
        states = np.einsum("ijk,ik->ij", rotations[t], states)
        for edge, z in zip(row, angles[t], strict=True):
            states = states @ ports.pulse(port[edge], z).T
    np.testing.assert_allclose(np.linalg.norm(states, axis=1), 1, atol=1e-12, rtol=0)
    return abs(states @ weave.TEST[h % 2].conj()) ** 2


def test_detector_forecast():
    rows = json.loads((HERE / "station.json").read_bytes())["rows"]
    geometry, rotations = chart(), turns()
    for key, row in rows.items():
        with np.load(VIEW / (key + ".npz")) as z:
            own = [z[k][:, 2] for k in ("lab", "lo", "hi")]
        probs = probabilities(row["home"], *own, geometry, rotations)
        np.testing.assert_allclose(probs, [row[k] for k in NAMES], atol=1e-11, rtol=0)


def test_all_preparations():
    manifest = json.loads((VIEW / "manifest.json").read_bytes())
    rows = json.loads((HERE / "station.json").read_bytes())["rows"]
    for key, name in (("plan", "STATION_PLAN.md"), ("alternative", "retime.json")):
        assert manifest[key] == sha256((HERE / name).read_bytes()).hexdigest()
    keys = [str(i) for i in range(1753001, 1753033)]
    assert set(keys) == set(rows) == set(manifest["cases"]) == set(station_run.BOOK)
    geometry = chart()
    for i, key in enumerate(keys):
        sites, q = TRIALS[(i // 2) % 2], (-1, 1)[i % 2]
        seed, h = int(key), sites[-1]
        file = VIEW / (key + ".npz")
        case, row = manifest["cases"][key], rows[key]
        assert tuple(case["setting"]) == (seed, h, q) == station_run.BOOK[key]
        assert case["file"] == sha256(file.read_bytes()).hexdigest()
        assert case["strict"] == 1
        assert [s["receiver"] for s in case["seals"]] == [0, 1279, h]
        assert len({s["active_sha256"] for s in case["seals"]}) == 1
        with np.load(file) as z:
            p = dict(z)
        n = len(p["word"])
        assert all(s["last_repair"] == n for s in case["seals"])
        assert case["writes"] == n == row["writes"]
        assert (row["home"], row["q"], row["sign"]) == (h, q, p["sign"][-1, 2])
        ids, angles = slots_and_words(p, sites, q, geometry)
        check_offer_draws(p, seed, sites, q, ids, angles)
        audit_sign_draw(seed, sites, p["sign"], row["ordinary"])


def test_group_power():
    """Enumerate all 2^16 signs in each detector and charge subgroup."""
    saved = json.loads((HERE / "station.json").read_bytes())
    report = station.report(VIEW)
    assert report["manifest"] == saved["manifest"]
    bits = np.arange(2**16)[:, None] >> np.arange(16) & 1
    for attr, val in (("home", 1033), ("home", 1038), ("q", -1), ("q", 1)):
        rows = [r for r in saved["rows"].values() if r[attr] == val]
        assert len(rows) == 16

        def mass(name):
            p = np.array([r[name] for r in rows])
            return np.prod(np.where(bits, p, 1 - p), axis=1)

        ordinary = mass("ordinary")
        for rival in ("rival", "flat"):
            success = np.maximum(ordinary, mass(rival)).sum() / 2
            for record in (saved, report):
                rate = record["scores"][rival][attr + str(val)]["optimal_equal_prior"]
                assert abs(success - rate) < 1e-11

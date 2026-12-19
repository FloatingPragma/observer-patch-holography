"""Receiver 79 by itself. Geometric, detector and covariance checks."""

import json
from functools import lru_cache
from pathlib import Path
from hashlib import sha256

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2, ncx2, norm

from ...unison_loom import balance
from .. import records
from ..rest.test_distance import geometry
from ..rest.test_rest import PIN
from .replay import MANIFEST

HERE = Path(__file__).parent
ALPHA = 0.01 / (6 * (1906 + 33))


@lru_cache(maxsize=1)
def chords(faces):
    return geometry([list(f) for f in faces])[1]


def receiver(root, key, digest):
    raw = (root / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == digest
    folder = root / key
    for name, pin in json.loads(raw)["cases"][key]["files"].items():
        assert sha256((folder / name).read_bytes()).hexdigest() == pin
    log = json.loads((folder / "home.json").read_bytes())
    with (
        np.load(folder / "pass.npz") as data,
        np.load(folder / "versions.npz") as saved,
    ):
        info, tape, _, receipt = records.deliver(log, dict(data), dict(saved), 79)
    assert receipt["receiver"] == 79 and "seed" not in info
    D = balance.design(info)[0]
    chord = chords(tuple(map(tuple, info["faces"])))
    lo, hi = D.argmax(0), D.argmin(0)
    words = records.sphere._codes(info).reshape(80, -1, 3).astype(int)
    loads = (words[:, :, -1] // 3 % 3).T
    slot = (tape["lab"][:, hi] == lo[:, None]).argmax(2)
    code = words[hi, np.arange(len(slot))[:, None], slot]
    f = code // 27 - code // 3 % 3
    before = np.vstack([info["initial_loads"], loads[:-1]])
    np.testing.assert_array_equal(f @ D.T, loads - before)
    lost = (before == 0).sum(1) != (loads == 0).sum(1)
    length = np.max(abs(f) * chord[lo, hi] / 32, axis=1)
    length[lost] = 0
    y = np.vstack([(tape["lo"][1:] + tape["hi"][1:]) / 2, tape["close"][-1]])
    C = balance.loops(info, D)
    B = 2 * C / np.sum(abs(C), axis=0)
    z = tape["rate"] @ np.array([0, 0.4, 0, -0.6])
    return D, B, f, loads, length, y, z


def kinetic(square, df, tail, upper=False):
    def gap(k):
        if upper:
            return tail - ncx2.cdf(square / 3, df, 4 * k)
        return ncx2.sf(square / 3, df, 4 * k) - tail

    return 0.0 if gap(0) >= 0 else brentq(gap, 0, max(100, 10 * square))


def test_prepared():
    report = json.loads((HERE / "volume.json").read_bytes())
    for arm in ("forward", "backward", "return", "wait"):
        key = "shuttle/L1-4912/" + arm
        _, _, _, load, width, y, _ = receiver(HERE / "sample", key, MANIFEST)
        np.testing.assert_array_equal(load[35], load[179])
        p, q = width[[36, 180]]
        left = kinetic(y[35] @ y[35], 120, 0.0001, upper=True)
        right = kinetic(y[179] @ y[179], 120, 0.0001)
        delta = max(0, np.sqrt(right) - np.sqrt(left))
        row = report["pair"][key]
        np.testing.assert_allclose(
            [delta, p, q], [row["D"], row["p"], row["q"]], atol=1e-11
        )
        if min(p, q) == 0:
            assert row["energy"] is None and row["curvature"] is None
        else:
            # The tight split of the norm difference equalizes the two costs.
            u = delta * np.sqrt(q) / (np.sqrt(p) + np.sqrt(q))
            v = delta * q**2 / (p**2 + q**2)
            np.testing.assert_allclose(row["energy"], p * u**2)
            np.testing.assert_allclose(row["curvature"], (2 / 3) * p**4 * v**2)


def whiten(diff, s, loops, known):
    # Innovation recursion for a tridiagonal covariance with off-diagonal -3.
    diag = 6 + (39 / 25) * s**2 if loops else np.full_like(s, 6.0)
    v = diag - 3 * known
    residual = diff[0]
    score = np.sum(residual**2 / v)
    for row in diff[1:]:
        residual = row + 3 * residual / v
        v = diag - 9 / v
        assert np.all(v > 0)
        score += np.sum(residual**2 / v)
    return score


def check_window(data, i, j, row):
    D, B, f, load, width, y, z = data
    y = np.vstack([np.zeros(120), y])
    cuts = np.flatnonzero(width[i:j] > 0) + i
    assert cuts.tolist() == row["cuts"]
    assert [i, j] == row["window"]
    U, s, _ = np.linalg.svd(B, full_matrices=False)
    assert np.count_nonzero(s > 1e-9) == 41
    U, s = U[:, :41], s[:41]
    np.testing.assert_allclose(D @ U, 0, atol=1e-12)
    change = np.diff(y[i : j + 1], axis=0)
    loop = z[i:j] @ B.T
    source = f[i:j]
    for name, r in [
        ("balance", change - source + loop),
        ("omit_transfers", change + loop),
        ("omit_loops", change - source),
    ]:
        x = whiten(r @ U, s, name != "omit_loops", i == 0)
        df = 41 * (j - i)
        tail = 2 * min(chi2.sf(x, df), chi2.cdf(x, df))
        got = row[name]
        assert df == got["df"]
        np.testing.assert_allclose(
            [got["chi2"], got["two_sided"]], [x, tail], rtol=1e-8, atol=1e-13
        )

    def center(a):
        return a - a.mean(0)

    if len(cuts) < 2:
        assert "norm" not in row
        return
    p = width[cuts]
    np.testing.assert_allclose(min(p), row["min_chord"])
    signal = center(y[cuts])
    norm2 = np.sum((signal @ U) ** 2)
    df = (len(cuts) - 1) * 41
    assert row["norm"]["df"] == df
    low = kinetic(norm2, df, ALPHA)
    np.testing.assert_allclose(
        [norm2, low], [row["norm"]["norm2"], row["norm"]["K"]], rtol=1e-8
    )
    bound = low * min(p) / len(p)
    np.testing.assert_allclose(row["norm"]["energy"], bound)
    np.testing.assert_allclose(row["norm"]["curvature"], bound * (2 / 3) * min(p) ** 3)
    transverse = center(np.cumsum(f - z @ B.T, axis=0)[cuts - 1] @ U) @ U.T
    gradient = np.linalg.lstsq(D, center(load[cuts - 1]).T, rcond=None)[0].T
    for name, axis in [("transverse", transverse), ("gradient", gradient)]:
        scale = np.sqrt(3 * np.sum(axis**2))
        if scale < 1e-10:
            assert row[name] is None
            continue
        matched = np.sum(axis * signal) / scale
        np.testing.assert_allclose(matched, row[name]["z"], atol=1e-10)
        # Test the claimed energy and curvature bounds on the equality cases
        # of the corresponding weighted Cauchy inequalities.
        lower = max(0.0, matched - norm.isf(ALPHA)) * scale
        for key, cost in [("energy", p / 12), ("curvature", p**4 / 18)]:
            trial = axis / cost[:, None]
            trial *= lower / np.sum(trial * axis)
            np.testing.assert_allclose(
                np.mean(cost * np.sum(trial**2, axis=1)), row[name][key]
            )


def test_selected():
    report = json.loads((HERE / "volume.json").read_bytes())
    data = receiver(HERE.parent / "rest" / "sample", "shuttle/L1-910326/quiet", PIN)
    check_window(data, 15, 127, report["selected"])


def test_all_ordinary():
    report = json.loads((HERE / "volume.json").read_bytes())
    assert report["alpha"] == ALPHA
    root = HERE.parent / "rest" / "sample"
    cases = json.loads((root / "manifest.json").read_bytes())["cases"]
    quiet = "shuttle/L1-4912/quiet"
    assert set(report["ordinary"]) == set(cases) | {quiet}
    for key, row in report["ordinary"].items():
        folder, digest = (HERE / "sample", MANIFEST) if key == quiet else (root, PIN)
        data = receiver(folder, key, digest)
        check_window(data, 1, len(data[2]), row)

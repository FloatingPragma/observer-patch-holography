"""Check all phase decisions via high-endpoint words at receiver 1279."""

from hashlib import sha256
import json
from math import exp, fsum, log
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix

from . import surveys
from ...chime import sphere

HERE = Path(__file__).parent


def census(info, tape):
    # Orient each column by walking the first directed side at the least
    # home at that corner. This needs only the delivered triangles.
    sides = {}
    for home, tri in enumerate(info["faces"]):
        for a, b in zip(tri, tri[1:] + tri[:1], strict=True):
            sides.setdefault(tuple(sorted((a, b))), []).append((home, a, b))
    pairs, corners = [], []
    for edge in sorted(sides):
        (i, a, b), (j, y, x) = sides[edge]
        assert i < j and (a, b) == (x, y)
        pairs.append((i, j))
        corners.append((a, b))
    s = np.zeros(642)
    for ix in sorted(range(len(pairs)), key=pairs.__getitem__):
        a, b = corners[ix]
        if not s[a]:
            s[a] = 1
        if not s[b]:
            s[b] = -1
    v = np.array(corners)
    senses = s[v] * [1, -1]
    e = np.repeat(np.arange(1920), 2)
    ring = coo_matrix((senses.ravel(), (v.ravel(), e)), shape=(642, 1920)).tocsr()

    T = info["passes"]
    left, right = np.array(pairs).T
    history = sphere._codes(info).reshape(1280, T, 3)
    gains, coin, last = np.empty((3, T, len(left)), dtype=np.int8)
    for t, row in enumerate(tape["lab"]):
        hit = row[right] == left[:, None]
        assert hit.sum() == len(left)
        w = history[right, t, hit.argmax(1)].astype(int)
        gains[t] = w // 27 - (w // 3) % 3
        coin[t] = w % 3 - (w // 3) % 3
        last[t] = coin[t] * hit[:, -1] * (row[left, -1] == right)
        assert np.all(coin[t] * (tape["lo"][t] - tape["hi"][t]) >= 0)
    return ring, gains, coin, last


def verify_mixture(row, scores, secondary):
    estimates = []
    error = 0
    for (s, v), windows in zip(scores, row["scores"], strict=True):
        for length, saved in zip((63, len(s)), windows, strict=True):
            obs = [fsum(s[:length]), fsum(v[:length])]
            expected = [saved["s"], saved["v"]]
            np.testing.assert_allclose(obs, expected, rtol=1e-10, atol=1e-9)
            error = max(error, max(abs(a - b) for a, b in zip(obs, expected)))
            for j in range(2, 9):
                for sign in (-1, 1):
                    lam = sign * 2.0 ** (-j)
                    if secondary:
                        x = lam * (s[:length] - 0.5 * lam * v[:length])
                        estimates.append(fsum(np.log1p((15 / 16) * np.expm1(x))))
                    else:
                        estimates.append(lam * (obs[0] - lam * obs[1] / 2))
    peak = max(estimates)
    value = peak + log(fsum(exp(v - peak) for v in estimates) / len(estimates))
    if secondary:
        value -= log(16)
    assert abs(row["log_e"] - value) < 1e-9
    assert (row["log_e"] >= log(3200)) == (value >= log(3200))
    return max(error, abs(value - row["log_e"]))


def check(info, tape, report):
    ring, gains, coin, last = census(info, tape)
    assert info["passes"] == report["writes"]
    assert np.count_nonzero(coin[1:-1]) == report["odd"]
    assert np.count_nonzero(last[1:-1]) == report["terminal"]
    assert np.any(last[1:-1] != 0, axis=1).sum() == report["labels"]
    flow, end = ((ring @ col.T).T for col in (gains, tape["close"]))
    star = (ring @ last[1:-1].T).T / 2
    affected = (abs(ring) @ np.abs(last[1:-1]).T).T > 0
    n = info["passes"] - 2
    a = np.zeros((n, 642))
    for k in range(4):
        # Most recent close has no correction. The j-th most recent
        # receives exactly the subsequent j transfers before the test.
        a[k:] += end[: n - k]
        for j in range(k):
            a[k:] += flow[k - j : n - j]
    a /= np.minimum(np.arange(1, n + 1), 4)[:, None]

    def rephase(t, angle):
        rates = tape["rate"][t]
        out = []
        for i, m in [(0, 9), (2, -6)]:
            x, y = rates[..., i], rates[..., i + 1]
            sn, cs = np.sin(angle / m), np.cos(angle / m)
            out.append((x * cs - y * sn, x * sn + y * cs))
        return out

    def compare(name):
        bulk = name.startswith("all_")
        same = name == "same"
        alpha = {"calibrated": 1, "reversed": -1}.get(name.split("_")[-1], 0)
        rot = -alpha * flow[1:-1] if bulk else (1 - alpha) * star - flow[1:-1]
        base = past if same else forecast
        test = rephase(slice(1, -1), 0) if same else rephase(slice(2, None), rot)
        signs = coin[1:-1] if bulk else last[1:-1]
        obs = []
        for cross in (False, True):
            q = np.zeros_like(star)
            for i, mult in enumerate((2, -3)):
                x, y = test[i]
                xp, yp = base[i]
                q += (mult / 30) * (y * xp - x * yp) if cross else (mult / 10) * y
            if name == "other":
                q[affected] = 0
                q = np.roll(q, -321, axis=1)
            # Form every edge score by signed differences before masking.
            col = (ring.T @ q.T).T * signs
            obs.append((col.sum(1), (col**2).sum(1)))
        return verify_mixture(report["tests"][name], obs, bulk)

    past = rephase(slice(None, -2), 0)
    forecast = rephase(slice(1, -1), a)
    return max(compare(k) for k in report["tests"])


def run(*roots):
    report = json.loads((HERE / "phase.json").read_bytes())
    text = (HERE / "PHASE.md").read_bytes()
    marker = b"<!-- End of fixed comparison -->\n"
    assert (
        sha256(text[: text.index(marker) + len(marker)]).hexdigest() == report["plan"]
    )
    for (name, row), root in zip(report["histories"].items(), roots, strict=True):
        info, tape, digest = surveys.open_survey(root, 1279)
        assert digest == row["manifest"]
        print(name, "max discrepancy", check(info, tape, row), flush=True)
        del info, tape


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))

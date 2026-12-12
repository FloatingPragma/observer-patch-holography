"""Audit the balanced electric form factors without assigning voltage zero."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "spatial_pair/records.json"


def bands(data):
    degree = np.zeros(80)
    lap = np.zeros((80, 80))
    for i, j in data["seams"]:
        lap[i, j] = lap[j, i] = -1
        degree[i] += 1
        degree[j] += 1
    lam, phi = eigh(lap + np.diag(degree), np.diag(degree))
    assert abs(lam[0]) < 1e-12 and len(lam) == 80
    phi = phi[:, 1:]
    q = np.arccos(1 - lam[1:])
    bins = np.digitize(q, np.arange(1, 4) * np.pi / 4)
    assert list(np.bincount(bins)) == [12, 28, 25, 14]
    return phi, bins


def sum_band(x, g):
    return np.stack([x[..., g == j].sum(axis=-1) for j in range(4)], axis=-1)


def control(data):
    # Other possible single-owner returns, purely counterfactual.
    v, g = bands(data)
    a, b = np.array([t["owners"] for t in data["targets"]]).T

    def all_anchors(t):
        return v[t, None, :] - v[None, :, :]

    left = all_anchors(a)
    right = all_anchors(b)
    sharp = sum_band((left**2 + right**2) / 2, g)
    mean = sum_band(((left + right) / 2) ** 2, g)
    rr = mean.sum(axis=0) / sharp.sum(axis=0)
    for j, u in enumerate(a):
        assert np.allclose(mean[j, u] / sharp[j, u], 0.5, rtol=0, atol=1e-12)
    return dict(
        nonmonotone=int((np.diff(rr, axis=-1) > 0).any(axis=-1).sum()),
        never_below_half=int((rr.min(axis=1) >= 0.5).sum()),
        final_at_least_half=int((rr[:, -1] >= 0.5).sum()),
        owner_12=rr[12].round(8).tolist(),
    )


def returns(rows, observed, inclusive, point, div):
    assert [r["outside_words"] for r in rows] == [
        list(b) for b in product((0, 1), repeat=2)
    ]
    unturned = []
    for row in rows:
        for name in ("coherent", "marked"):
            p = np.array(row[name]["probabilities"]) / div
            w = np.array(row[name]["work_by_band"]) / div
            assert p.shape == (2, 3) and w.shape == (2, 3, 4)
            assert min(p.min(), w.min()) >= 0
            assert np.max(abs(p.sum(axis=1) - 1)) < 2e-12
            assert np.max(abs(w.sum(axis=1) - inclusive)) < 4e-12
            assert np.max(abs(w[:, 1] - w[:, 2])) < 2e-12
            assert np.max(abs(p[:, 1] - p[:, 2])) < 2e-12
            z = 2 * p[:, 0] - 1
            # Profile.blank at both phases, with no subtraction of the returns.
            expect = inclusive / 2 + z[:, None] * (observed - inclusive / 2)
            assert np.max(abs(expect - w[:, 0])) < 4e-12
            if name == "marked":
                assert not np.any(z)
                continue
            assert abs(complex(*z)) > 0.94
            difference = 2 * w[:, 0] - w.sum(axis=1)
            cross = (difference[0] + 1j * difference[1]) / complex(*z)
            measured = (w[0].sum(axis=0) + cross) / 2
            assert np.max(abs(measured - observed) / point) < 2e-10
            unturned.append(w[0, 0])
    return np.mean(unturned, axis=0)


def physical(data, receipt):
    assert receipt["source_sha256"] == sha256(SOURCE.read_bytes()).hexdigest()
    assert (
        receipt["design_sha256"]
        == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    assert receipt["divisions"] == data["divisions"] == 10**12
    assert len(receipt["trials"]) == 24
    phi, g = bands(data)
    i, j = np.array(data["seams"]).T
    measured = []
    for n, bank in enumerate(data["banks"]):
        raw = []
        for k, trial in enumerate(bank["targets"]):
            a, b = data["targets"][k]["owners"]
            p = np.array(data["targets"][k]["position"]) / data["divisions"]
            assert np.array_equal(p, [0.5, 0.5])
            c = bank["compensators"][k]
            # Measured work on the entire balanced circuit, in charge units.
            delta = np.array(
                [u["signed"] for u in [trial["untagged"], *trial["sharp"]]]
            ) - np.array(trial["removed"]["signed"])
            signal = -delta / (3 * data["divisions"])
            r, left, h = signal @ (phi[i] - phi[j])
            observed = sum_band(r**2, g)
            inclusive = sum_band((left**2 + h**2) / 2, g)
            # Prediction with no work data. Keep the actual three returns.
            el, er = phi[[a, b]] - phi[c].mean(axis=0)
            point = sum_band((el**2 + er**2) / 2, g)
            expected = sum_band(((el + er) / 2) ** 2, g)
            gap = sum_band((phi[a] - phi[b]) ** 2 / 4, g)
            assert np.min(point) > 0.01
            assert max(abs(observed - expected)) < 2e-12
            assert max(abs(inclusive - point)) < 2e-12
            assert max(abs(inclusive - observed - gap)) < 2e-12
            # Reference shift applied to both the physical work and prediction.
            for zero in phi:
                v = phi - zero
                assert np.max(abs(signal @ (v[i] - v[j]) - [r, left, h])) < 1e-13
                assert np.max(abs(v[[a, b]] - v[c].mean(axis=0) - [el, er])) < 1e-13
            rows = [
                t for t in receipt["trials"] if (t["bank"], t["receiver"]) == (n, k)
            ]
            unturned = returns(rows, observed, inclusive, point, data["divisions"])
            raw.append([observed, inclusive, point, unturned])

        def report(triple):
            obs, inc, pt, unturned = triple
            return dict(
                blank_fraction=(unturned / inc).round(9).tolist(),
                power=(obs / pt).round(9).tolist(),
                inclusive=(inc / pt).round(9).tolist(),
                loss=(inc - obs).round(9).tolist(),
                lost_per_profile=((inc - obs) / np.bincount(g)).round(9).tolist(),
            )

        measured.append(
            dict(positions=[report(t) for t in raw], pooled=report(np.sum(raw, axis=0)))
        )
    return measured


def result():
    data = json.loads(SOURCE.read_text())
    return dict(
        design_sha256=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        manifest_sha256=data["manifest_sha256"],
        returns_sha256=sha256((HERE / "returns.json").read_bytes()).hexdigest(),
        balanced=physical(data, json.loads((HERE / "returns.json").read_text())),
        changed_return=control(data),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(result(), indent=2))

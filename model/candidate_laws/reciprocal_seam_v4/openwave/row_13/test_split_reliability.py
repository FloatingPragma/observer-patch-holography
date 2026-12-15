"""Independent checks of coherent leakage, active costs and the thresholds."""

from hashlib import sha256
import json
from math import pi

import numpy as np
from scipy.sparse import csr_matrix

from . import split_reliability as r

DATA = json.loads(r.OUT.read_bytes())


def test_compression():
    # Compare with the exact Schur complement, including complex off-diagonals.
    rng = np.random.default_rng(1203)

    def sample(n, k):
        return rng.standard_normal((n, k)) + 1j * rng.standard_normal((n, k))

    for n, k in [(3, 1), (14, 4), (19, 6)]:
        basis = np.linalg.qr(sample(n, n))[0]
        w, y = basis[:, :k], basis[:, k:]
        a = sample(n, n - 2)
        h = a @ a.conj().T / n
        for s in r.PENALTY.values():
            low = r.compression(csr_matrix(w), csr_matrix(h), s)
            mix = y.conj().T @ h @ w
            exact = w.conj().T @ h @ w - mix.conj().T @ np.linalg.solve(
                y.conj().T @ h @ y + s * np.eye(n - k), mix
            )
            assert np.linalg.eigvalsh(exact - low).min() > -1e-9
            assert (
                np.linalg.eigvalsh(h - w @ low @ w.conj().T + s * y @ y.conj().T).min()
                > -1e-9
            )


def test_price_frames():
    # Each compressed visit agrees with an independent forward evolution.
    for side in "NP":
        g, b = r.paid.f.panel(side)
        rng = np.random.default_rng(13)
        z = rng.standard_normal((len(g.y), 3)) + 1j * rng.standard_normal((len(g.y), 3))
        z /= np.linalg.norm(z, axis=0)
        for j in range(4):
            v = b[:, :360]
            w, price, pre = r.midpoint(g, v, j)
            x = pre @ z
            assert np.max(abs(w.conj().T @ x - v.T @ z)) < 1e-11
            y = z
            for h, layer in zip(price, r.paid.layers(j), strict=True):
                assert (
                    np.max(
                        abs(
                            x.conj().T @ (h @ x) - y.conj().T @ (g.generator(layer) @ y)
                        )
                    )
                    < 1e-11
                )
                y = g.layer(layer) @ y


def peak(four):
    a, b, u, v = np.asarray(four)
    m = (a + b) / 2
    return m + np.linalg.norm([a - m, u - m, v - m])


def test_reliability():
    assert DATA["peak_sha256"] == sha256(r.paid.OUT.read_bytes()).hexdigest()
    blank = json.loads(r.paid.REF.read_bytes())
    gap = json.loads(r.OUT.with_name("paid_gap.json").read_bytes())
    for side, free, success, cap in [
        ("N", 0.003, 0.802, 0.986),
        ("P", 0.0038, 0.942, 1.263),
    ]:
        for j, row in enumerate(DATA[side]):
            assert row["weights"] == r.WEIGHTS[side][j]
            assert min(row["weights"]) >= 0 and sum(row["weights"]) == 1000
            assert peak(np.asarray(row["free"]) / r.UNIT) + 4 * 0.00002 < free
            assert abs(row["free"][0] / r.UNIT - gap[side][j]["gap"][0][0]) < 1e-8
            d = row["lower_milli"] / 1000
            assert success * d - r.PENALTY[side] * (1 - success) - 1e-8 > cap + 0.0008
        # Is a peak this high attainable on the free pair?
        b = blank[side][1][0]
        reference = (
            peak(
                [
                    (b[0][i] + pi / 2 * sum(a[i] for a in b[1:])) / blank["unit"]
                    for i in range(4)
                ]
            )
            - 4 * 0.00012
        )
        witness = DATA[side][3 if side == "N" else 0]["challenge"]
        prices = [(f + pi / 2 * sum(q)) / r.UNIT for f, *q in witness["visits"]]
        weight = 0.90 if side == "N" else 1.0
        assert weight * witness["success"] / r.UNIT - 0.0001 > (
            0.60 if side == "N" else 0.88
        )
        assert weight * max(prices) + (1 - weight) * 0.954 + 0.00041 < reference
        if side == "N":
            for visit in blank[side][3]:
                assert (visit[0][0] + pi / 2 * sum(a[0] for a in visit[1:])) / blank[
                    "unit"
                ] + 0.00012 < 0.954


def test_aligned_means():
    blank = json.loads(r.paid.REF.read_bytes())
    limits = {
        "N": ([0.85260, 0.86144, 0.86737, 0.86086], 0.718, 0.00142),
        "P": ([0.92583, 0.91077, 0.94261, 0.95924], 0.782, 0.00239),
    }
    for side, (caps, prob, small) in limits.items():
        s = r.PENALTY[side]
        for j, record in enumerate(DATA[side]):
            # Keep one input across settings. First average its four visits,
            # then maximize over inputs. The four probes keep their starting phases across stops.
            prices = []
            for fields, *signs in blank[side][j]:
                prices.append(
                    (np.asarray(fields[:4]) + pi / 2 * np.sum(signs, axis=0)[:4])
                    / blank["unit"]
                )
            if j == 3:
                assert -peak(-prices[0]) - 0.00048 > (0.46 if side == "N" else 0.361)
            total = np.asarray(record["weights"]) @ prices / 1000
            assert peak(total) + 0.00048 < caps[j]
            d = record["lower_milli"] / 1000
            assert (caps[j] + 2 * 0.00012 + 2e-8 + s) / (d + s) < prob
            assert -peak(-np.array(record["free"]) / r.UNIT) - 0.00008 > small


def test_cheap_simultaneous_answers():
    """Resolve a commuting subset of the split on D, independently two ways."""
    for side, src, size, limit in [
        ("N", r.lines.N_PHASE, 48, 0.00017),
        ("P", r.lines.P_PHASE, 49, 0.00065),
    ]:
        g, all_split = r.paid.f.panel(side)
        active = r.paid.f.LAYERS[3]
        assert active == (3,)
        h = g.generator(active)
        # Restrict to triples retained by the live swap. Construct the columns
        # by occupied rank and pair them geometrically, without gate indices.
        words = g.data[0]
        vacant = (words == 0).argmax(axis=1)
        keep = np.sum((words == 1) & (np.arange(10) < vacant[:, None]), axis=1) == 3
        layouts = words[keep]
        address = {tuple(row): i for i, row in enumerate(layouts)}
        mate = np.array(
            [
                address.get(tuple(row[[0, 1, 2, 4, 3, 5, 6, 7, 8, 9]]), -1)
                for row in layouts
            ]
        )
        accept = mate >= 0
        columns = all_split[:, :360][:, accept]
        assert columns.shape == (12600, 240)
        reduced = (columns.T @ (h @ columns)).toarray()
        assert np.linalg.norm((h @ columns).toarray() - columns @ reduced) < 1e-11
        energy, basis = np.linalg.eigh(reduced)
        cheap = basis[:, energy < 0.334]
        assert (
            cheap.shape[1] == size and np.max(energy[energy < 0.334]) <= 1 / 3 + 1e-12
        )
        select = columns @ cheap
        # Direct block prices. Identical colours have sign minus inside
        # the alternating triple. Identical weak labels have sign plus.
        small = np.zeros((360, 360))
        electric = np.sum(g.data[3][keep, :-1] ** 2, axis=1) / 108
        for i in np.flatnonzero(accept):
            j = mate[i]
            sign = -1 if layouts[i, 3] == layouts[i, 4] == 1 else 1
            small[i, i] = electric[i] + pi / 4
            small[j, i] -= sign * pi / 4
        assert np.max(abs(small[accept][:, accept] - reduced)) < 1e-12
        data, y = r.lines.lines(side, json.loads(src.read_bytes()))
        assert np.array_equal(data[0], words)
        x = y.reshape(-1, 2)
        for layer in r.paid.f.LAYERS[:3]:
            x = g.layer(layer) @ x
        observed = np.sum(abs(select.T @ (x @ r.paid.f.cuts.s.probes())) ** 2, axis=0)
        assert -peak(-observed) - 0.00008 > limit
        # A sharp two-order launch passes with certainty at the first stop.
        word = list(map(int, "111405111" + ("5" if side == "N" else "4")))
        i = address[tuple(word)]
        launch = (all_split[:, i] + all_split[:, mate[i]]).toarray().ravel() / np.sqrt(
            2
        )
        target = (46 if side == "N" else 19) / 108
        assert np.linalg.norm(h @ launch - target * launch) < 1e-12
        assert abs(np.linalg.norm(all_split[:, :360].T @ launch) - 1) < 1e-12
        profile = []
        for layer in r.paid.layers(3):
            profile.append(np.vdot(launch, g.generator(layer) @ launch).real)
            launch = g.layer(layer) @ launch
        assert max(profile) > (3.93 if side == "N" else 3.71)

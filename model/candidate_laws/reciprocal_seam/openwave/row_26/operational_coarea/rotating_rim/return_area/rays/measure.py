"""Held oblique pulse gains and the conditional ray prediction for a fast patch."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import root

HERE = Path(__file__).parent
QREF = Q(31, 256)
K = QREF / (1 + QREF)
AXES = np.array([[1, 0], [0.5, np.sqrt(0.75)]])
LABELS = ("open", "Y", "B", "C")
BEARINGS = (0, 90, 60, 120)
LEFT, RIGHT = np.array([[-2.0, 0.5], [2.0, 0.5]])
SPEED = 1 / np.sqrt(6)


def rotation(angle):
    x = np.deg2rad(angle)
    return np.array([[np.cos(x), -np.sin(x)], [np.sin(x), np.cos(x)]])


def packet(launch, side):
    """Recover the lowest group velocity from each single-step signed transfer.

    The two new phase settings use the exact periodic transfer and its gradient.
    The masses only supply a diagonal similarity, leaving the eigenvalues fixed.
    """
    n = launch["ports"]
    i, j, b = np.asarray(launch["sixths"]).T
    offsets = np.array([0, 1, -1])
    m = i // n
    shift = np.column_stack([offsets[m // 3], offsets[m % 3]]) @ AXES
    i = i % n
    mass = np.ones(n)
    mass[0] = side**2 - n + 1
    y = -b * np.sqrt(mass[i] / mass[j]) / 18

    def velocity(normal, angle):
        A = np.zeros((n, n), complex)
        gains = y * np.exp(1j * angle * (shift @ normal))
        np.add.at(A, (i, j), gains)
        np.testing.assert_allclose(A, A.T.conj(), atol=1e-14, rtol=0)
        eigen, vector = eigh(A, subset_by_index=[0, 0])
        assert eigen[0] > 0
        theta = 2 * np.arcsin(np.sqrt(eigen[0]) / 2)
        v = vector[:, 0]
        slope = (v[i].conj() * gains * v[j] * 1j).real @ shift
        return slope * side / (2 * np.sin(theta))

    def read(normal):
        return (4 * velocity(normal, 0.03) - velocity(normal, 0.06)) / 3

    return read


def unit(v):
    return v / np.linalg.norm(v)


def crossing(metric):
    """Minimize time from LEFT to RIGHT through the diamond's two upper facets."""

    def segments(z):
        p = np.array([-1 + z[0], z[0]])
        q = np.array([1 - z[1], z[1]])
        d = q - p
        mid = metric @ d / np.sqrt(d @ metric @ d)
        return np.array([p - LEFT, d, RIGHT - q]), np.array(
            [unit(p - LEFT), mid, unit(RIGHT - q)]
        )

    def snell(z):
        a, b, c = segments(z)[1]
        return [(a - b) @ [1, 1], (b - c) @ [-1, 1]]

    z = root(snell, [0.5, 0.5], tol=1e-12).x
    paths, momenta = segments(z)
    a, b, c = momenta
    assert min(z) > 0 and max(z) < 1
    assert np.max(np.abs(snell(z))) < 1e-12
    # Outward constraints on both entry points, including grazing equality.
    assert (a - b)[0] > -1e-12 and (c - b)[0] > -1e-12
    return z, paths, momenta


def ray(L, angle, label, banks):
    # The C lock is the reflected B lock on a regular period.
    to_chart = rotation(angle)
    if label == "C":
        to_chart = np.diag([1, -1]) @ to_chart
    u = {"open": np.zeros(2), "Y": AXES[0], "B": AXES[1], "C": AXES[1]}[
        label
    ] @ to_chart
    metric = np.eye(2) - 2 * np.outer(u, u) / (L**2 + 1)
    z, paths, momenta = crossing(metric)
    reference = sum(v @ p for v, p in zip(paths, momenta, strict=True))
    bearings = np.arctan2(paths[:, 1], paths[:, 0])
    # Held directional test. Query the group velocities on the three predicted
    # normals, without any use of the ray times or angles in the gain inversion.
    observed = []
    for idx, p in enumerate(momenta):
        bank = banks[label if idx == 1 else "open"]
        observed.append(to_chart.T @ bank(to_chart @ unit(p)))
    v = np.array(observed)
    measured = sum(
        np.linalg.norm(d) / np.linalg.norm(w) for d, w in zip(paths, v, strict=True)
    )
    held = np.arctan2(v[:, 1], v[:, 0])
    assert np.max(abs(held - bearings)) < 1e-7
    assert abs(measured - reference / SPEED) < 1e-6
    return dict(
        heights=z.tolist(),
        directions=bearings.tolist(),
        held_velocity=v.tolist(),
        held_time=measured,
        return_change=2 * (reference - 4) / SPEED,
        turn=bearings[-1] - bearings[0],
    )


def masks(flash):
    """Compare work-only weights with all received flash marks in both layouts."""
    rows = []
    for k in (0, 1, 2):
        rec = flash["panels"][0]["predictions"][k]
        bill = Q(rec["work"])
        p = (16 * bill - 27) / 245
        weights = [(1 - p) * (1 - 2 * K), p, K * (1 - p), K * (1 - p)]
        for panel in flash["panels"]:
            bank = panel["predictions"][k]
            assert Q(bank["work"]) == bill
            r, t = map(Q, bank["vacancy"])
            for signal in (0, 1):
                tally = [Q(0)] * 4
                for row in panel["rows"]:
                    if not row["heard"][signal]:
                        continue
                    mask = row["mask"]
                    n = sum(mask)
                    assert n <= 1
                    key = 0 if n == 0 else 1 + mask.index(1)
                    tally[key] += (
                        (1 - QREF) ** (3 - n) * QREF**n * (1, r, t)[row["first"]]
                    )
                assert sum(tally) == Q(bank["retained"])
                assert [x / sum(tally) for x in tally] == weights
        rows.append(dict(work=str(bill), weights=list(map(str, weights))))
    return rows


def survey():
    raw = {k: (HERE.parent / f"{k}.json").read_bytes() for k in ("listen", "angular")}
    banks = masks(json.loads(raw["listen"]))
    p = np.array([list(map(float, map(Q, b["weights"]))) for b in banks])
    panels = []
    for panel in json.loads(raw["angular"])["panels"]:
        L = panel["side"]
        if L not in (4, 8):
            continue
        signals = {
            key: packet(row["signals"], L)
            for key, row in zip(LABELS[:3], panel["rows"], strict=True)
        }
        signals["C"] = signals["B"]
        for angle in BEARINGS:
            paths = [ray(L, angle, key, signals) for key in LABELS]
            views = np.array([[x["return_change"], x["turn"]] for x in paths])
            means = p @ views
            panels.append(
                dict(
                    side=L,
                    angle=angle,
                    paths=paths,
                    mean=means.tolist(),
                    higher_minus_lower=(means[-1] - means[0]).tolist(),
                )
            )
    return dict(
        inputs={k: sha256(v).hexdigest() for k, v in raw.items()},
        mask_order=LABELS,
        banks=banks,
        panels=panels,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    a = json.loads(json.dumps(survey()))
    if parser.parse_args().verify:
        b = json.loads((HERE / "readings.json").read_bytes())
        for x, y in zip(a.pop("panels"), b.pop("panels"), strict=True):
            for u, v in zip(x.pop("paths"), y.pop("paths"), strict=True):
                assert u.keys() == v.keys()
                for k in u:
                    np.testing.assert_allclose(u[k], v[k], atol=1e-8, rtol=0)
            assert x.keys() == y.keys()
            for k in x:
                np.testing.assert_allclose(x[k], y[k], atol=1e-12, rtol=0)
        assert a == b
        print("Verified conditional ray paths, receipt weights and oblique velocities.")
    else:
        print(json.dumps(a, indent=2))

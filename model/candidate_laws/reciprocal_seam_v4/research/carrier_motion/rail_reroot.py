"""Separate both ends of ten angular responses by moving the silent receiver."""

import argparse
import json
from math import exp

import numpy as np
import sympy as sy

from ..patch_transfer import transfer
from . import flight
from .rail_motion import LABELS, read
from .rail_pool import (
    GRID,
    HERE,
    QUESTIONS,
    SHOTS,
    STOPS,
    Cut,
    calibration,
    digest,
    estimate_chart,
    exact,
)

SEED = 202612161841
# A unit angular sign lies in [-1,1]. An absence indicator lies in [0,1].
EPS = 0.001


def stations(tree, root):
    """Visit the contacts from the silent home. Each other home senses exactly one port."""
    ports = {root: None}
    while len(ports) < len(tree) + 1:
        old = len(ports)
        for a, b, p, q, _ in tree:
            if a in ports and b not in ports:
                ports[b] = q
            elif b in ports and a not in ports:
                ports[a] = p
        if len(ports) == old:
            raise ValueError("No connected registration")
    return ports


def acquire(tree, law, settings, rng):
    """Pool by setting and return. Only the silent reference is named."""
    V = flight.spectrum()
    sources = V[list(settings)]
    pos = np.einsum("aij,bji->ba", sources, V).real
    neg = np.einsum("aij,bji->ba", sources, V.conj()).real
    records = []
    for root in range(11):
        ports = stations(tree, root)
        active = [j for j in range(11) if j != root]
        ix = [ports[j] for j in active]
        plus = law[:, active] @ pos[ix]
        minus = law[:, active] @ neg[ix]
        miss = np.repeat(law[:, root, None], 3, axis=1)
        p = np.stack([miss, plus, minus, 1 - miss - plus - minus], axis=2)
        assert p.min() > -1e-12
        records.append(
            [
                [
                    rng.multinomial(SHOTS, t.clip(min=0) / t.clip(min=0).sum())
                    for t in block
                ]
                for block in p
            ]
        )
    return np.array(records)


def minor_test(table, threshold):
    """Exact Sylvester certificate on decimal-rounded or rational observations."""
    gram = table.T * table - threshold**2 * sy.eye(table.cols)
    minors = [gram[:i, :i].det() for i in range(1, table.cols + 1)]
    if not all(x > 0 for x in minors):
        raise ValueError("Independent contrasts unresolved")
    return list(map(str, minors))


def contrast(raw, root=1):
    """Allow an arbitrary intercept per trial and another per detection."""
    a = raw[root]
    column = SHOTS - a[:, 0, 0]
    x = sy.Matrix(np.column_stack([column, a[:, :, 2] - a[:, :, 1]])) / SHOTS
    centered = (sy.eye(6) - sy.ones(6) / 6) * x
    return minor_test(centered, sy.Rational(1, 100))


def recover(raw, ends):
    """Only incoming and outgoing totals and incidence. No axes, codes or field bins."""
    if (
        raw.shape != (11, 6, 3, 4)
        or raw.min() < 0
        or not (raw.sum(axis=-1) == SHOTS).all()
    ):
        raise ValueError("Incomplete angular records")
    absence = raw[:, :, 0, 0]
    y = raw[:, :, :, 2] - raw[:, :, :, 1]
    out = []
    odd = []
    even = []
    errors = []
    for i, j in ends:
        A = np.column_stack([absence[j], -absence[i]])
        change = y[i] - y[j]
        # Maximize the measured absolute two-row determinant. All possible choices
        # are covered by the simultaneous count bounds.
        volume = abs(A[:, 0, None] * A[None, :, 1] - A[:, 1, None] * A[None, :, 0])
        ts = list(map(int, np.unravel_index(np.argmax(volume), volume.shape)))
        if volume.max() == 0:
            raise ValueError("No independent variation at the ends")
        inv = sy.Matrix(A[ts]).inv()
        z = inv * sy.Matrix(change[ts])
        rad = [
            sum(abs(w) for w in inv[k, :]) * SHOTS * sy.Rational(3, 1000)
            for k in (0, 1)
        ]
        if max(rad) >= sy.Rational(16, 100):
            raise ValueError("Unresolved end contrasts")
        odd.append((z[0, :] - z[1, :]) / 2)
        even.append((z[0, :] + z[1, :]) / 2)
        errors.append(sum(rad) / 2)
        out.append(
            {
                "times": ts,
                "ends": np.array(z, dtype=float).tolist(),
                "radius": list(map(float, rad)),
            }
        )
    # AB and BC and the difference between common components at AJ and BC.
    # A single additive vector per hit cancels on all three rows.
    C = sy.Matrix.vstack(odd[1], odd[2], even[6] - even[2])
    proof = minor_test(C, sy.Rational(3, 10))
    err2 = 3 * (errors[1] ** 2 + errors[2] ** 2 + (errors[6] + errors[2]) ** 2)
    if err2 >= sy.Rational(1, 100):
        raise ValueError("Angular uncertainty too large")
    return absence / SHOTS, out, proof


def interpret(raw, ends, settings, code, rows):
    """Assign each end separately after the continuous comparison."""
    ports = []
    for row in rows:
        pair = []
        for direction, radius in zip(row["ends"], row["radius"], strict=True):
            error = abs((-code[:, settings]) / GRID - np.array(direction))
            labels = np.where((error <= radius + 1 / GRID).all(axis=1))[0]
            if len(labels) != 1:
                raise ValueError("Ambiguous angular assignment")
            pair.append(int(labels[0]))
        ports.append(pair)
    word = [z[0] for z in ports]
    opposite = [int(np.argmin(code[z[1]])) for z in ports]
    _, chart = estimate_chart(settings, word, code, ends)
    _, other = estimate_chart(settings, opposite, code, ends)
    assert chart["gram"] == other["gram"]
    y = (raw[:, :, :, 2] - raw[:, :, :, 1]) / SHOTS
    absence = raw[:, :, 0, 0] / SHOTS
    checks = []
    for k, (i, j) in enumerate(ends):
        other = [a for a in range(6) if a not in rows[k]["times"]]
        head, tail = ports[k]
        prediction = (
            absence[i, :, None] * code[tail, settings]
            - absence[j, :, None] * code[head, settings]
        ) / GRID
        checks.extend((y[i] - y[j] - prediction)[other].ravel())
    assert len(checks) == 120 and max(map(abs, checks)) < 3 * EPS + 2 / GRID
    return ports, chart["gram"], float(max(map(abs, checks)))


def split(ports, code):
    """The two oriented endpoint charts are reflections in the same plane."""
    Z = exact(code)
    front = -Z[[v[0] for v in ports], :] / 2
    back = Z[[v[1] for v in ports], :] / 2
    odd = (front + back) / 2
    normal = (front - back) / 2
    assert odd.rank() == 2 and normal.rank() == 1
    assert (normal[:6, :]).is_zero_matrix
    assert all(normal[j, :] == normal[6, :] for j in range(6, 10))
    assert (odd * normal.T).applyfunc(sy.expand).is_zero_matrix
    u = normal[6, :]
    h2 = (u * u.T)[0].expand()
    reflection = sy.eye(12) - 2 * u.T * u * sy.radsimp(1 / h2)
    assert (front * reflection - back).applyfunc(sy.expand).is_zero_matrix
    assert h2 == (5 - sy.sqrt(5)) / 10
    return str(h2)


def make(mount=False):
    c = Cut(mount)
    a, b, u, r = transfer.sources()
    assert u["signals_sha256"] == c.meta["inputs"]["rail_signals.json"]
    assert b["edges"] == c.tree and [a["homes"][h] for h in LABELS] == c.homes
    laws = transfer.replay(a, b, r)[0][0, STOPS]
    ends = [row[:2] for row in c.tree]
    c.meta["inputs"].update(
        {
            f: digest(HERE / f)
            for f in [
                "rail_pool.json",
                "rail_stream.json",
                "flight.py",
                "../patch_transfer/transfer.py",
            ]
        }
    )
    rng = np.random.default_rng(SEED)
    code = calibration()
    arms = {}
    pool = read("rail_pool")
    for name, settings in QUESTIONS.items():
        raw = acquire(c.tree, laws, settings, rng)
        absence, estimates, proof = recover(raw, ends)
        ports, G, miss = interpret(raw, ends, settings, code, estimates)
        assert G == pool["arms"][name]["gram"]
        assert [z[0] for z in ports] == pool["arms"][name]["recovered"]
        # Independent field frequencies were withheld until this comparison.
        ref = np.array(pool["arms"][name]["populations"]) / SHOTS
        reference = np.column_stack([1 - ref.sum(axis=1), ref])
        peak = float(abs(reference - absence.T).max())
        assert peak < 0.001
        arms[name] = {
            "counts": raw.tolist(),
            "angles": estimates,
            "ports": ports,
            "normal_squared": split(ports, code),
            "contrast_minors": proof,
            "affine_minors": contrast(raw),
            "peak_held": miss,
            "held_signs": 120,
            "held_populations": 66,
            "peak_population": peak,
        }
    # For the original G instrument a constant per hit and two linear components suffice.
    # One coordinate of the four used directions is common.
    used = [z[0] for z in arms["P"]["ports"]]
    assert arms["P"]["ports"] == arms["Q"]["ports"]
    assert len(set(code[used, 4])) == 1
    risk = 2 * (2 * 11 * 6 * (3 + 1)) * exp(-SHOTS * EPS**2 / 2)
    assert risk < 0.00006
    joint_risk = risk + 2 * 132 * exp(-SHOTS * EPS**2 / 2)
    assert joint_risk < 0.00007
    return {
        "scope": "2a and 2b. Move the silent station on independent stopped copies. Common release, unchanged comparison order. Opposite end responses estimated separately.",
        "source": c.meta,
        "order": LABELS,
        "edges": ends,
        "seed": SEED,
        "copies": SHOTS,
        "stops": STOPS,
        "settings": QUESTIONS,
        "angular_error": EPS,
        "absence_error": EPS / 2,
        "risk": risk,
        "risk_with_field_comparison": joint_risk,
        "maximum_end_radius": 0.160,
        "contrast_min_singular_population": 0.20,
        "arms": arms,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))

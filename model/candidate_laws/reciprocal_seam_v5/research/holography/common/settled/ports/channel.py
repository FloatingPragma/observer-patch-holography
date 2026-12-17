"""An exterior dual-rail route, an independent route and a larger sender at fork 204."""

import json
from functools import cache
from itertools import product
from math import hypot, pi, sin
from pathlib import Path

import numpy as np

from ..returns import prefix, survey

HERE = Path(__file__).resolve().parent
A, B, C, D = 730, 777, 731, 782
X, Z = 728, 776
V, H, Y = 545, 556, 559
L, T, U = 722, 550, 729
BASE = 1600534000
MAIN = (X, C, A, B, D)
REF = (V, H, L, Y)
CROSS = ((A, B), (B, D), (C, A), (A, B))
AUX = ((Z, X), (X, C), (C, A))
PILOT = ((H, Y), (V, L))
RESTORE = ((H, T), (T, U), (U, C), (U, T), (T, H), (L, V), (V, H))

law = survey.dynamics


def registration():
    audited = survey.read()
    assert set(prefix.branch().values()) == {1 / 4}
    r = json.loads((survey.HERE / "sites.json").read_text())
    table = {row[0] + r["base"] - BASE: row for row in r["rows"]}
    guard = {}
    pairs = {}
    incoming = {}
    for h in sorted({*MAIN, *REF, Z, T, U}):
        rec = table[h]
        bits = bytes.fromhex(rec[3])
        charge = law.Q[rec[4]] + sum(e for e in rec[5] if e != -128)
        assert bits[1] in (0, 1) and charge in (0, 1)
        guard[h] = (bits[1], charge)
        for j, (peer, rank) in enumerate(survey.lens.links(rec).items()):
            if not rank:
                continue
            k = peer + r["base"] - BASE
            if k not in table:
                continue
            y = table[k]
            other = y[2].index(rec[0])
            assert survey.lens.links(y)[rec[0]] == rank and y[5][other] == -rec[5][j]
            a, b = bits[4 + j], bytes.fromhex(y[3])[4 + other]
            assert (a & 3, a >> 2 & 3) == (b >> 2 & 3, b & 3)
            pairs[h, k] = (rank, rec[5][j])
            incoming[h, k] = (a & 3, a >> 2 & 3)
    assert incoming[A, C] == (0, 0) and incoming[B, D] == (1, 0)
    assert {i for i, v in guard.items() if v == (1, 0)} == {D, H, L}
    assert {i for i, v in guard.items() if v == (1, 1)} == {T, U}
    needed = {*CROSS, *AUX, *PILOT, *RESTORE}
    assert pairs[X, C] == pairs[V, H] == (19, 0) and pairs[C, A] == pairs[H, Y] == (
        31,
        0,
    )
    assert pairs[C, U] == (3, 0) and pairs[B, D] == (28, 0) and pairs[A, B] == (27, 0)
    assert pairs[X, Z] == (20, 1) and pairs[Z, X] == (20, -1)
    assert all(pairs[e][1] == 0 for e in needed - {(Z, X)})
    assert [h - BASE for h in audited["line"][1:3]] == [Y, H]
    assert [h - BASE for h in audited["line"][5:9]] == [C, A, B, D]
    return {
        "manifest": audited["manifest"],
        "sites_sha256": survey.PIN,
        "base": BASE,
        "primary_inputs_AC_BD": [incoming[A, C], incoming[B, D]],
        "load_charge": guard,
        "rank_field": {f"{i}-{j}": pairs[i, j] for i, j in sorted(needed)},
    }


@cache
def pulse(field, n):
    """All four inputs in order 00, 04, 40, 44. No record between the n visits."""
    M = np.zeros((4, 4), complex)
    for j, (a, b) in enumerate(product((0, 4), repeat=2)):
        f = law.Sector([(0, 1)], {0: a, 1: b}, [field])
        for w, l, v in zip(f.words, f.fluxes, f.evolve(n), strict=True):
            assert l == (field,)
            M[(2 * w[0] + w[1]) // 4, j] = v
    return M


def apply(v, pair, n=2, field=0):
    order = (*pair, *(i for i in range(v.ndim) if i not in pair))
    z = v.transpose(order).reshape((4, -1))
    return (pulse(field, n) @ z).reshape(v.shape).transpose(np.argsort(order))


def route(keys, edges, v, fixed=None):
    for a, b in edges:
        v = apply(v, (keys.index(a), keys.index(b)), field=(fixed or {}).get((a, b), 0))
    return v


def ket(bits):
    v = np.zeros((2,) * len(bits), complex)
    v[tuple(bits)] = 1
    return v


def transfers():
    W = np.eye(4)[:, [0, 2, 1, 3]]
    for field in (-1, 0, 1):
        assert np.max(abs(pulse(field, 2) - W * np.exp(-2j * field**2 / 108))) < 2e-14
    worst = 0
    for row in product(range(2), repeat=len(MAIN)):
        x, c, a, b, d = row
        y = route(MAIN, CROSS, ket(row))
        worst = max(worst, float(np.linalg.norm(y - ket((x, b, d, c, a)))))
        w = route(MAIN, AUX[1:], y)
        assert np.linalg.norm(w - ket((b, d, x, c, a))) < 1e-13
    for row in product(range(2), repeat=len(REF)):
        v, h, l, y = row
        w = route(REF, PILOT, ket(row))
        assert np.linalg.norm(w - ket((l, y, v, h))) < 1e-13
    assert worst < 1e-13
    return worst


def position(v, axis):
    return float(np.linalg.norm(v.take(1, axis=axis)) ** 2)


def probes():
    # Start at A with the primary outside. The final axis is the local auxiliary Z.
    keys = MAIN + (Z,)
    rows = []
    for r, t in ((0, 0), (2, 0), (1, 0), (1, 3)):
        v = apply(ket([0, 0, 1, 0, 0, 0]), (1, 2), r)
        v = apply(v, (0, 1), t)
        w = route(keys, CROSS + AUX, v, {(Z, X): -1})
        y = apply(w, (3, 4), 1)
        x = apply(apply(w, (2, 3), 1), (3, 4), 1)
        m = position(w, 3) + position(w, 4)
        z = position(w, 3) - position(w, 4)
        f = position(y, 3) - position(y, 4)
        g = position(x, 3) - position(x, 4)
        quadratures = [m, f - 2 * g, -f, z]
        left = v[:, 1, 0].ravel()
        right = v[:, 0, 1].ravel()
        inner = np.vdot(left, right)
        truth = [
            np.vdot(left, left).real + np.vdot(right, right).real,
            2 * inner.real,
            2 * inner.imag,
            np.vdot(left, left).real - np.vdot(right, right).real,
        ]
        assert np.max(abs(np.array(truth) - quadratures)) < 1e-13
        rows.append(
            {
                "encoder_CA_CX": [r, t],
                "m_z_f_g": np.round([m, z, f, g], 12).tolist(),
                "m_X_Y_Z": np.round(quadratures, 12).tolist(),
            }
        )
    mat = np.array([r["m_X_Y_Z"] for r in rows])
    assert np.linalg.matrix_rank(mat) == 4
    return rows


def preparation(colors, inside=D):
    # Wider access before writing a message. Preserve each changed electric link.
    labels = dict.fromkeys([*MAIN, *REF, T, U], 0)
    labels.update({inside: 4, L: 4, H: 4, T: colors[0], U: colors[1]})
    fields = {}
    probs = []
    for a, b in RESTORE:
        e = fields.get((a, b), -fields.get((b, a), 0))
        f = law.Sector([(a, b)], {a: labels[a], b: labels[b]}, [e])
        assert len(f.words) == 2
        p = abs(f.evolve(2)[1]) ** 2
        final = dict(zip(f.owners, f.words[1], strict=True))
        assert (final[a], final[b]) == (labels[b], labels[a])
        labels.update(final)
        fields[a, b] = f.fluxes[1][0]
        fields[b, a] = -fields[a, b]
        probs.append(float(p))
    assert [labels[i] for i in (*MAIN, *REF)] == [
        0,
        4,
        0,
        4 * int(inside == B),
        4 * int(inside == D),
        0,
        4,
        0,
        0,
    ]
    assert all(value == 0 for value in fields.values())
    assert all(fields.get((i, j), 0) == 0 for i, j in CROSS + AUX[1:])
    return probs


def marked():
    # Charge and load read between the individual visits of each swap.
    rows = []
    for bits in ((1, 0), (0, 1)):
        v = ket([0, *bits, 0, 0]).real
        for i, j in CROSS:
            a, b = MAIN.index(i), MAIN.index(j)
            v = (v + v.swapaxes(a, b)) / 2
        rows.append(v.sum(axis=(0, 1, 2)).reshape(-1).tolist())
    return rows


def dimensions():
    """Enumerate independent messages at fixed sender occupation and read delivered loads."""

    def width(count, reference, spare):
        outputs = set()
        choices = product((0, 1), repeat=2) if reference else [(0, 1)]
        for v, h in choices:
            if v + h != 1:
                continue
            for c, a in product((0, 1), repeat=2):
                if c + a != count:
                    continue
                main = route(MAIN, CROSS, ket([0, c, a, 0, int(count == 0 or spare)]))
                pilot = route(REF, PILOT, ket([v, h, int(not spare), 0]))
                outputs.add(
                    (
                        int(np.argmax(abs(main).reshape(-1, 4).sum(axis=0))),
                        int(np.argmax(abs(pilot).reshape(-1, 4).sum(axis=0))),
                    )
                )
        return len(outputs)

    return {
        "CA_only": [width(n, False, False) for n in (1, 0)],
        "CA_and_VH": [width(n, True, False) for n in (1, 0)],
        "with_spare_if_ready": [width(1, True, spare) for spare in (False, True)],
    }


def run():
    data = registration()
    transfers()
    p = preparation([1] * 2)
    for inside in [B, D]:
        for colors in product((1, 2, 3), repeat=2):
            assert np.max(abs(np.array(preparation(colors, inside)) - p)) < 1e-13
    g = pi / 4
    w = hypot(g, 1 / 216)
    prob = (g * sin(2 * w) / w) ** 2
    assert np.max(abs(np.array(p) - [prob, prob, 1, prob, prob, 1, 1])) < 1e-13
    return {
        "inputs": data,
        "contact_order": {
            "main": CROSS,
            "clear_A": AUX,
            "reference": PILOT,
            "wider": RESTORE,
        },
        "word_checks": 48,
        "column_error_bound": 1e-13,
        "zero_error_dimensions_outside_inside": dimensions(),
        "probes": probes(),
        "marked_BD_00_01_10_11": marked(),
        "wider_success_probabilities": p,
        "calibration_success": prob,
        "all_prepared": prob**4,
        "two_attempts_per_move": (1 - (1 - prob) ** 2) ** 4,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))

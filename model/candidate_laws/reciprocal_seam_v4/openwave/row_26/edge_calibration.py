"""Triple entropy slopes, contact transport and a finite overlap inequality."""

from hashlib import sha256
from itertools import permutations
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import live_source as src
from . import score_clock

OUT = Path(__file__).with_suffix(".json")
R = sqrt(7)
COST = np.array([0, (7 - R) / 2, (7 + R) / 2, 7])
RANK = np.array([10, 8, 8, 1])


def target(g):
    w = RANK * np.exp(-g * COST)
    return w / w.sum()


def reference(g, layers):
    """Stationary full-colour extension, only for gains passing positivity."""
    s, low_branch, h, a = np.exp(-g * COST)
    r = 2 * (low_branch - h) / R
    alpha = a + r
    beta = r + 1j * (2 * (low_branch + h) - 4 * alpha) / 3
    delta = s - alpha - r
    margin = alpha / 9 - abs(beta) / 5
    assert margin > 0 and delta > 0
    ids = np.arange(243).reshape((3,) * 5)
    sym = np.zeros((243, 243))
    for perm in permutations(range(5)):
        sym[ids.ravel(), ids.transpose(perm).ravel()] += 1
    z = RANK @ np.array([s, low_branch, h, a])
    f = (beta / (2 - 1j) ** 2) * (layers[1] @ layers[0])
    return (
        alpha / 9 * np.eye(243) + (f + f.conj().T) / 2 + delta * 10 / 21 * (sym / 120)
    ) / z, margin / z


def tables(rho, layers, counts=7):
    out = []
    for j in range(counts):
        if j % 2:
            idx = np.arange(243).reshape((3,) * 5).T.ravel()
            data = src.branch_meter(rho[np.ix_(idx, idx)])[::-1]
        else:
            data = src.branch_meter(rho)
        out.append(np.column_stack([data, 1 - data.sum(axis=1)]))
        gate = layers[j % 2]
        rho = gate @ rho @ gate.conj().T
    return np.array(out)


def witness(regions):
    # Last two axes are triple (left, middle, right), then S,L,H,A.
    _, low_branch, h, a = np.moveaxis(regions, -1, 0)
    low = (low_branch + h + 3 * R / 8 * (low_branch - h)) / 2
    high = low_branch + h - low
    return (
        2 * low[..., 1]
        - 1.5 * (low[..., 0] + low[..., 2])
        + 12 * high[..., 1]
        + 8 * a.sum(axis=-1)
    )


def integer_window(weights=(1,) * 7):
    """Weighted sum on inventory 221. Clear thirds and all dyadic denominators."""
    words = sorted(set(permutations((0, 0, 1, 1, 2))))
    eye = np.eye(len(words))

    def permute(order):
        return eye[[words.index(tuple(word[i] for i in order)) for word in words]]

    swap = []
    for i in range(4):
        order = list(range(5))
        order[i : i + 2] = [i + 1, i]
        swap.append(permute(order))
    turn = (1 - 1j) * eye + (1 + 1j) * np.array(swap)
    # 2T per contact. 4U includes the reflection for the next origin.
    u = permute(range(4, -1, -1)) @ turn[0] @ turn[2]
    assert not (u.conj().T @ u - 16 * eye).any()

    def scaled(i, j):
        # Six times mixed and alternating. q12 is 12 times the corrected score.
        a, b = swap[i], swap[j]
        m = 2 * (2 * eye - a @ b - b @ a)
        alt = eye - a - b - a @ b @ a + a @ b + b @ a
        q12 = (
            18 * (eye - a) + 12 * (eye - b) + 3 * turn[i].conj().T @ (eye - b) @ turn[i]
        )
        k = 7 * m - q12 + 14 * alt
        return 8 * m + 3 * k, 8 * m - 3 * k, 16 * alt

    low_branch, h, a = map(
        np.array, zip(scaled(0, 1), scaled(2, 1), scaled(2, 3), strict=True)
    )
    single = (
        4 * low_branch[1]
        - 3 * (low_branch[0] + low_branch[2])
        + 24 * h[1]
        + 16 * a.sum(axis=0)
    )
    assert abs(single).max() < 2**16
    acc = weights[-1] * single
    for j, w in enumerate(weights[-2::-1], 1):
        acc = w * 16**j * single + u.conj().T @ acc @ u
    assert np.array_equal(acc, acc.round()) and not acc.sum(axis=1).any()
    assert np.array_equal(acc, acc.conj().T)
    return acc, 192 * 16 ** (len(weights) - 1)


def check_positive(acc):
    """A zero row sum removes one row and column. Integer Sylvester test."""
    z = acc[:-1, :-1]
    a = np.block([[z.real, -z.imag], [z.imag, z.real]]).astype(np.int64).tolist()
    old = 1
    signs = []
    while a:
        pivot = a[0][0]
        assert pivot > 0
        signs.append(pivot)
        update = []
        for row in a[1:]:
            entries = []
            for x, y in zip(row[1:], a[0][1:], strict=True):
                t, r = divmod(x * pivot - row[0] * y, old)
                assert r == 0
                entries.append(t)
            update.append(entries)
        old, a = pivot, update
    return len(signs), sha256("\n".join(map(str, signs)).encode()).hexdigest()


def edge(rho, layers):
    """Endpoint repeats before, during and after A, on separate launches."""
    a, b = layers
    previous = b.conj().T @ rho @ b
    after = a @ rho @ a.conj().T
    # The charts are transported with each test ray.
    out = []
    for state, site, right in ((previous, 3, True), (rho, 2, False), (after, 3, True)):
        pair = src.o.region(state, site, 2)
        out.append(np.vdot(src.repeat_effect(right), pair).real)
    return np.array(out)


def held_test(ref, layers, g):
    w = target(g)
    r = edge(ref, layers)
    cases = dict()
    for label, sign in (("plus", 1), ("minus", -1), ("marked", 0)):
        rho = np.zeros_like(ref)
        rho[1, 1] = rho[9, 9] = 0.5
        rho[9, 1] = -sign * 0.5j
        rho[1, 9] = sign * 0.5j
        data = edge(rho, layers)
        table = tables(rho, layers, 1)[0, 2]
        measured = (table - w) @ (-np.log(w / RANK))
        predicted = -4 * g * (data - r) @ np.array([2, 3, 2])
        assert abs(measured - predicted) < 1e-12
        cases[label] = dict(
            repeats=src.encode(data),
            triple=src.encode(table),
            slope=src.encode(measured),
        )
    return dict(reference=src.encode(r), trials=cases)


def read():
    chart = src.shared_relays.preparation(4)
    _, layers = src.inputs()
    g = 2 * src.o.patch.prepare()[0] / 7
    rho, margin = reference(g, layers)
    ref = tables(rho, layers)
    assert abs(ref - target(g)).max() < 1e-12
    p = 3 - 4 * src.repeats(rho, layers)[0, 0]
    w = pi**2 / 8
    acc, den = integer_window()
    count, digest = check_positive(acc)
    short, scale = integer_window((3, 2, 0, 0, 5))
    n, sha = check_positive(short)
    cases = {}
    for name, v in zip(("U", "X", "Y"), score_clock.launches(), strict=True):
        hist = tables(np.outer(v, v) / (v @ v), layers)
        slopes = (hist - ref) @ -np.log(target(g) / RANK)
        assert abs(slopes - g * ((hist - ref) @ COST)).max() < 1e-12
        cases[name] = dict(
            first=src.encode(hist[0]),
            slopes=src.encode(slopes[:2]),
            mean=src.encode(witness(hist).mean()),
        )

    def hypothetical(gain):
        row = target(gain)
        return dict(
            gain=src.encode(gain),
            table=src.encode(row),
            mean=src.encode(witness(np.tile(row, (3, 1)))),
        )

    return dict(
        chart=chart,
        unit=src.UNIT,
        order=["S", "L", "H", "A"],
        counts=list(range(7)),
        compatible=hypothetical(g),
        pair_gap=src.encode(src.o.patch.slope(p)),
        eigenvalue_floor=src.encode(margin),
        cases=cases,
        ends=held_test(rho, layers, g),
        short=dict(
            weights=[3, 2, 0, 0, 5],
            integer_denominator=scale,
            positive_minors=n,
            minors_sha256=sha,
        ),
        one=hypothetical(1),
        trace_scale=hypothetical(w),
        integer_denominator=den,
        positive_minors=count,
        minors_sha256=digest,
        proper_area=None,
        proper_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))

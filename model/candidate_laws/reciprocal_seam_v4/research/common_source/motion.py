"""Free matching on all colour orders of the ten with up to two vacancies."""

import json
from itertools import combinations, permutations

import numpy as np

from ...dynamics import RATE, _layers
from ..contact_price import release
from ..free_records.box import cli
from ..group_records.records import word, LAYOUTS
from ..tie_code.path import path
from ..tie_code.study import Q, camera, source
from .tags import EVEN, ODD

COUNTS = (0, 1, 2, 4, 8, 16, 37)
ARMS = {
    "even": EVEN,
    "left": np.array([0, 1, -1]) / np.sqrt(2),
    "right": np.array([1, -1, 0]) / np.sqrt(2),
    "middle": ODD,
}


def route(n, mounted):
    a, leg = path(mounted)
    seats = a[1 - n :] + [leg]
    data = json.loads(
        (camera.HERE.parents[1] / "row_04" / "phase-aperture.json").read_bytes()
    )
    levels = {(u, v): p for u, v, p, *rest in data["gateways"] if p}
    edges = list(zip(seats, seats[1:]))
    priority = [levels[tuple(sorted(e))] for e in edges]
    order = sorted(range(n - 1), key=priority.__getitem__)
    schedule = [
        [order[k] for k in layer] for layer in _layers([edges[k] for k in order])
    ]
    return dict(holders=seats, priorities=priority, layers=schedule)


def colour():
    # The five columns span the full orbit of the signed launch. Verify closure.
    labels = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    odd = camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    basis = [np.array([odd.get(t, 0) for t in labels]) / np.sqrt(48)]
    moves = [
        [labels.index(t[:k] + t[k : k + 2][::-1] + t[k + 2 :]) for t in labels]
        for k in range(5)
    ]
    for b in basis:
        for s in moves:
            y = b[s]
            for r in basis:
                y -= r * (y @ r)
            if np.linalg.norm(y) > 1e-11:
                basis.append(y / np.linalg.norm(y))
    z = np.column_stack(basis)
    np.testing.assert_allclose(z.T @ z, np.eye(5), rtol=0, atol=2e-14)
    swaps = [z.T @ z[s] for s in moves]
    for s, m in zip(moves, swaps, strict=True):
        np.testing.assert_allclose(z[s], z @ m, rtol=0, atol=2e-14)
    return swaps


def sector(n):
    forms = []
    for u in combinations(range(10), 2):
        for lower in combinations(sorted(set(range(10)) - set(u)), 2):
            forms.append([4 if i in u else 5 if i in lower else 1 for i in range(10)])
    spaces = np.array(list(combinations(range(n), 10)))
    w = np.zeros((len(spaces), len(forms), n), np.int16)
    for sheet, seats in zip(w, spaces, strict=True):
        sheet[:, seats] = forms
    w = w.reshape(-1, n)
    stride = 6 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    codes = w @ stride
    order = codes.argsort()
    w, codes = w[order], codes[order]
    cuts = np.cumsum(np.asarray(Q)[w], axis=1)
    assert np.all(np.diff(codes) > 0) and np.all(cuts[:, -1] == 0)
    templates = np.array(
        [word(a, p, g) for p in range(2) for g in range(3) for a in LAYOUTS]
    )
    requests = stride[spaces] @ templates.T
    ids = codes.searchsorted(requests)
    np.testing.assert_array_equal(codes[ids], requests)
    return (w, stride, codes, cuts), spaces, ids.reshape(len(spaces), 2, 3, 27)


def gate(k, data, transforms):
    w, _, _, _ = data
    stay, move, swap = release.block(k, RATE, *data)
    i = np.flatnonzero(w[:, k] != w[:, k + 1])
    j = swap[i]
    left, right = stay[i, :, None], move[j, :, None]
    rank = (w[:, :k] == 1).sum(axis=1)
    cc = (w[:, k] == 1) & (w[:, k + 1] == 1)
    groups = [(np.flatnonzero(cc & (rank == r)), t) for r, t in enumerate(transforms)]

    def apply(v):
        v[i] = left * v[i] + right * v[j]
        for rows, u in groups:
            if rows.size:
                v[rows] = u @ v[rows]

    return apply


def quadratic(x, m):
    return float((x @ m @ x).real)


def analyse(v, ids, compact, shifted, span, centre):
    result = {}
    gap = span > 10
    flat = v.reshape(-1, 6)
    np.testing.assert_allclose(flat.conj().T @ flat, np.eye(6), rtol=0, atol=3e-12)
    for p, name in enumerate(("N", "P")):
        col = slice(3 * p, 3 * p + 3)

        def effect(mask, label=p):
            # Resolve each weak placement, then compare the three colour signs.
            z = v[ids[mask, label].ravel(), 0, col]
            return z.conj().T @ z

        tags = effect(compact)
        effects = {
            "retained": tags,
            "other": effect(compact, 1 - p),
            "translated": effect(shifted),
            "compact": None,
        }
        if gap.any():
            x = v[~gap, :, col].reshape(-1, 3)
            effects["compact"] = x.conj().T @ x
        else:
            effects["compact"] = np.eye(3)
        x = v[:, :, col]
        effects["mean_span"] = np.einsum("nki,n,nkj->ij", x.conj(), span, x)
        if centre is not None:
            effects["centre"] = np.einsum("nki,n,nkj->ij", x.conj(), centre, x)
        result[name] = dict(
            max_retained=float(np.linalg.eigvalsh(tags)[-1]),
            arms={
                arm: {key: quadratic(a, m) for key, m in effects.items()}
                for arm, a in ARMS.items()
            },
        )
    return result


def run(n, mounted=False, split=False, counts=COUNTS):
    geometry = route(n, mounted)
    layers = geometry["layers"]
    data, spaces, ids = sector(n)
    w, _, _, cuts = data
    compact = spaces[:, -1] - spaces[:, 0] == 9
    start = int(n > 10)
    shifted = compact & (spaces[:, 0] != start)
    loc = np.arange(10) + start
    if split:
        assert n == 12
        loc[:6] -= 1
    initial = np.flatnonzero((spaces == loc).all(axis=1)).item()
    occupied = w != 0
    span = n - occupied.argmax(axis=1) - occupied[:, ::-1].argmax(axis=1)
    centre = (cuts[:, 5] - cuts[:, 2]) / 3 if n == 10 else None
    transforms = [
        (np.eye(5) + s + np.exp(-2j * RATE) * (np.eye(5) - s)) / 2 for s in colour()
    ]
    gates = [gate(k, data, transforms) for k in range(n - 1)]
    phase = np.exp(-1j * (cuts**2).sum(axis=1) / 108)[:, None, None]
    v = np.zeros((len(w), 5, 6), complex)
    v[ids[initial].reshape(6, 27), 0, np.arange(6)[:, None]] = np.array(
        [(-1) ** sum(a) for a in LAYOUTS]
    ) / np.sqrt(27)
    rows = []
    for t in range(max(counts) + 1):
        if t in counts:
            rows.append(
                dict(count=t, **analyse(v, ids, compact, shifted, span, centre))
            )
        if t < max(counts):
            v *= phase
            for k in layers[t % len(layers)]:
                gates[k](v)
    return dict(**geometry, initial=loc.tolist(), readings=rows)


def read(mounted=False):
    chart, _ = source(mounted)
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        filled=run(10, mounted, counts=(0, 1, 2, 4, 8)),
        one=run(11, mounted, counts=(0, 1, 2)),
        two=run(12, mounted),
        split=run(12, mounted, True),
    )


if __name__ == "__main__":
    cli(read, __file__)

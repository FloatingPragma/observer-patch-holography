"""One lower and the full reduced E pulse, without a measured handoff."""

from functools import cache
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, eye, kron

from ..rest_reference import step
from . import single_stop as solo

OUT = Path(__file__).with_suffix(".json")
LOWER = 116
DISTANCES = (22, 28, 34)
STOP = 44


@cache
def gate(n, keys):
    """Joint generator at constant electric price, in the ordered position basis."""
    a = np.array(keys, dtype=int)
    b = a + 1
    h = (1 + 1j) / 2
    pos = np.arange(n)
    swap = pos.copy()
    swap[a] = b
    swap[b] = a
    single = eye(n, format="csr") * (1 - h) + csr_matrix(
        (np.full(n, h), (pos, swap)), shape=(n, n)
    )
    # Off contact these are independent partial swaps. On contact the
    # two different letters experience one turn. Remove double occupancy.
    two = kron(single, single, format="coo")
    cut = np.zeros(n * n, bool)
    left = n * a + b
    right = n * b + a
    both = np.r_[left, right]
    cut[both] = True
    cut[pos * (n + 1)] = True
    ok = ~cut[two.row]
    joint = csr_matrix(
        (
            np.r_[two.data[ok], np.full(len(both), 1 - h), np.full(len(both), h)],
            (np.r_[two.row[ok], both, both], np.r_[two.col[ok], both, right, left]),
        ),
        shape=(n * n, n * n),
    )
    return single, joint


@cache
def incoming():
    """QR of D gives a small exact ensemble of E launches. Keep all columns."""
    idx, g = solo.d.source(1 / 80, ((0, 1),))
    u = np.stack([solo.d.evolution(360)[j] for j in idx[g != 0]], axis=1)
    _, r = np.linalg.qr(u[:, :, 1], mode="reduced")
    return np.sqrt(np.pi) * (u[:, :, 0] * g[g != 0]) @ r.T


@cache
def calendar():
    w = step.wire(False)
    layers = w["layers"]
    prefix = step.schedule(layers, step.N - 1)[2]
    return layers, prefix


def apply(pair, bonds, inverse=False):
    v, y = pair
    u, t = gate(len(v), tuple(bonds))
    if inverse:
        u, t = u.conj(), t.conj()
    return u @ v, t @ y


def aligned(pair, back=False):
    prefix = calendar()[1]
    for bonds in prefix[::-1] if back else prefix:
        pair = apply(pair, bonds, back)
    return pair


def prepare(d, phase=1):
    src = solo.d.TAP - (LOWER - 2 * d)
    x = incoming()[src : src + step.N]
    assert len(x) == step.N
    assert abs(np.linalg.norm(x) - np.linalg.norm(incoming())) < 1e-14
    v = np.zeros(step.N, complex)
    v[LOWER : LOWER + 2] = np.array([1, phase]) / np.sqrt(2)
    assert not np.any(x[LOWER:])
    return v, (v[:, None, None] * x[None, :, :]).reshape(step.N**2, -1)


def delta(pair, b):
    """Difference of the live and blank distributions of the lower."""
    v, y = pair
    mark = np.sum(abs(y) ** 2, axis=1).reshape(len(v), len(v))
    assert np.trace(mark) == 0 and abs(np.sum(mark) - b) < 1e-12
    return (mark.sum(axis=1) - b * abs(v) ** 2) / (1 + b)


def trial(d, phase):
    n = step.N
    weights = np.arange(n) - LOWER - 0.5
    b = float(np.linalg.norm(incoming()) ** 2)
    v, y = prepare(d, phase)
    x = y.reshape(n, n, -1)[LOWER] / v[LOWER]
    for bonds in calendar()[1][::-1]:
        op = gate(n, tuple(bonds))[0].conj()
        v, x = op @ v, op @ x
        assert (
            np.flatnonzero(np.linalg.norm(x, axis=1) > 0)[-1]
            < np.flatnonzero(abs(v) > 0)[0]
        )
    pair = v, (v[:, None, None] * x[None, :, :]).reshape(n * n, -1)
    blank = np.flatnonzero(abs(v) > 0)
    occupied = np.flatnonzero(np.linalg.norm(x, axis=1) > 0)
    assert occupied.max() < blank.min()
    # The first sweep cannot couple the two launches, even at their tips.
    left, right = int(occupied.max()), int(blank.min())
    for layer in calendar()[0]:
        left += int(left in layer)
        right -= int(right - 1 in layer)
        assert left < right
    raw = []
    measured = []
    straight = prepare(d, phase)
    ref = []
    turns = [list(range(start, n - 1, 2)) for start in (0, 1)]
    for t in range(STOP + 1):
        contrast = delta(pair, b)
        raw.append(float(contrast @ weights))
        ref.append(float(delta(straight, b) @ weights))
        if t == STOP:
            blank_law = abs(pair[0]) ** 2
            live_law = blank_law + contrast
            assert min(live_law) >= -1e-15
            both = np.stack([live_law, blank_law])
            tail = np.cumsum(both[:, ::-1], axis=1)[:, ::-1][:, 1:]
            bins = tail[0] - tail[1]
            ruler = dict(
                live=live_law.tolist(),
                blank=blank_law.tolist(),
                weakest=float(bins.min()),
                inner_min=float(bins[64:81].min()),
                at_66=float(bins[66]),
            )
        if t in (0, 20, 30, 40, 41, 42, STOP):
            clean = delta(aligned(pair), b)
            np.testing.assert_allclose(clean, delta(straight, b), rtol=0, atol=2e-14)
            measured.append(
                dict(
                    sweep=t,
                    raw=raw[-1],
                    aligned=float(clean @ weights),
                    total_variation=float(np.sum(abs(contrast)) / 2),
                )
            )
        if t < STOP:
            for key in turns:
                straight = apply(straight, key)
            for layer in calendar()[0]:
                pair = apply(pair, layer)
    return dict(
        cells=d,
        phase=phase,
        end=ruler,
        tip=int(occupied.max()),
        first_sweep_bounds=[left, right],
        near=int(blank.min()),
        observations=measured,
        aligned=ref,
        raw=raw,
    )


def contrasts(rows, mode):
    x = np.array([r[mode] for r in rows])
    acc = np.diff(x, 2, axis=1)
    active = acc[:, 19:]
    # An inward Newton response with one constant has all three
    # distance-squared products equal and negative at a common age.
    coeff = active * np.square(DISTANCES)[:, None]
    same = np.flatnonzero(np.all(coeff < 0, axis=0))
    best = int(same[np.argmin(np.ptp(coeff[:, same], axis=0))]) if len(same) else None
    peak = np.min(np.ptp(coeff, axis=0))
    return dict(
        mode=mode,
        phase=rows[0]["phase"],
        first=20,
        last=STOP - 1,
        inward_at_all=(same + 20).tolist(),
        closest_inward=best + 20 if best is not None else None,
        products=coeff[:, best].tolist() if best is not None else None,
        minimum_spread=float(peak),
        at_40=coeff[:, 20].tolist(),
        at_41=coeff[:, 21].tolist(),
        two_sweep_41=(
            (x[:, 39] - 2 * x[:, 41] + x[:, 43]) * np.square(DISTANCES) / 4
        ).tolist(),
        maximum_error_for_spread=float(peak / (4 * sum(d * d for d in DISTANCES[-2:]))),
    )


def report():
    trials = [trial(d, h) for h in (1, -1) for d in DISTANCES]
    cal = solo.measure(incoming())
    return dict(
        scope="Prepared Level 4 guide. Mean shifts in links, readings on matched continuing writes.",
        level=4,
        release=step.s.RELEASE,
        seed=step.s.SEED,
        manifest=step.PIN,
        archive=step.DIGEST,
        holder_pair=step.SITES[LOWER : LOWER + 2],
        prefix=len(calendar()[1]),
        input=cal,
        moments=solo.decode(cal, 0.5).tolist(),
        trials=trials,
        checks=[
            contrasts(trials[i : i + 3], mode)
            for mode in ("raw", "aligned")
            for i in (0, 3)
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")

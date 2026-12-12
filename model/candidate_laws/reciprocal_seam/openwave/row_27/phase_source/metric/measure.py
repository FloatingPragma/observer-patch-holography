"""Stationary source and two reflection-symmetric matter clocks near face 9."""

import argparse
import json
from pathlib import Path

import numpy as np
import networkx as nx

from .....electric import swap_term
from ...pentagon_light.proper_frequency.measure import (
    CHARGE,
    DISK,
    N,
    Detector,
    Modes,
    Survey,
    marker,
    receipt,
)
from ..measure import reflect
from ....row_26.vacuum_release.composite.sample import spoke
from ...pentagon_light.atlas import rim

HERE = Path(__file__).resolve().parent
SOURCE = (512, 768, 256, 1024)
CLOCKS = ((13, 15, 5, 10, 62), (13, 15, 1, 2, 62))
WAIT = 24
SEED = 220127


def tours(det):
    """The colour at 62 can launch either signed mark on every preparation."""
    g = nx.Graph(det.s.full.seams)
    g.remove_nodes_from(set(SOURCE).union(*CLOCKS) - {62})
    cycle = [a for a, _ in rim(det.s, 429)]
    approach = nx.shortest_path(g, 62, cycle[0])
    path = approach + cycle[:0:-1] + approach[::-1]
    for sign, route in ((1, path), (-1, path[::-1])):
        state = {i: 0 for i in path}
        state[62] = 3
        shift = np.zeros(det.ch.S)
        for a, b in zip(route, route[1:]):
            assert (state[a], state[b]) == (3, 0)
            w = swap_term(3, 0)
            state[a], state[b] = w.left, w.right
            shift[det.idx[min(a, b), max(a, b)]] += w.flux * np.sign(b - a)
        assert state[62] == 3
        np.testing.assert_array_equal(
            shift, sign * det.ch.C[:, det.faces[429]].toarray().ravel()
        )
    return list(map(int, path))


def instrument(det, modes, owners, letters):
    """Two minimum fields, the exchange write and its transverse displacement."""
    a, b = owners[:2]
    j = det.idx[a, b]
    step = swap_term(*letters[:2])
    k = np.zeros(det.ch.S)
    k[j] = step.flux

    def minimum(word):
        q = np.zeros(det.ch.owners)
        q[list(owners)] = CHARGE[list(word)]
        assert not q.sum()
        return modes.D.T @ modes.solve.solve(q[1:])

    x = minimum(letters)
    y = minimum((step.left, step.right, *letters[2:]))
    assert np.linalg.norm(modes.D @ (x + k - y)) < 1e-10
    d = ((det.ch.C.T @ k) @ modes.faces) / modes.factor
    return x, y, d, j, step.flux


def sample(z, rng):
    p = (1 + np.stack([z.real, z.imag], axis=-1)) / 2
    k = rng.binomial(N, np.round(p, 10))
    x = 2 * k / N - 1
    y = x[..., 0] + 1j * x[..., 1]
    assert np.max(abs(y - z)) < DISK
    return k, y


def read_angle(k):
    x = 2 * np.asarray(k) / N - 1
    z = x[..., 0] + 1j * x[..., 1]
    assert np.min(abs(z)) > DISK
    product = np.prod(z, axis=1)
    change = np.angle(product[1] * product[0].conj()) / 2
    error = np.arcsin(DISK / abs(z)).sum() / 2
    return [float(change - error), float(change + error)]


def time_clock(det, modes, base, owners, events, rng):
    a, b, d, edge, write = instrument(det, modes, owners, (5, 4, 1, 2, 3))
    assert write == 3
    assert max(abs(field @ (base[0] - base[1])) for field in (a, b)) < 1e-12
    t = np.array([x["mark"] for x in events])
    assert t[1] - t[0] == WAIT
    freq = modes.theta
    sender = det.faces[429]
    assert det.ch.area("corners")[sender] == 1
    kick = modes.faces[sender] * modes.lam / modes.factor
    imag = (
        np.sin(np.maximum(0, t - WAIT)[:, None] * freq) - np.sin(t[:, None] * freq)
    ) * kick
    optical = 2 * (imag @ d)
    visibility = np.exp(-d @ d / 2)
    records = {}
    for name, branch in (("empty", [np.zeros_like(a)]), ("even", base), ("odd", base)):
        # Trace over the orthogonal parked source words. Neither amplitude
        # interferes with the other in the external matter measurement.
        rates = []
        for source in branch:
            left, right = a + source, b + source
            rates.append((left @ left - right @ right) / 108)
        assert np.ptp(rates) < 1e-12
        seam = np.rint(
            1e9 * (np.array([a[edge], b[edge]]) + np.mean([x[edge] for x in branch]))
        ).astype(int)
        # The pilot calculation needs just the two signed edge readings.
        predicted = -write * sum(seam) * WAIT / (108e9)
        phase = np.outer(t, rates)
        assert np.max(abs(phase)) < np.pi / 2
        z = (
            visibility
            * np.mean(np.exp(1j * phase), axis=1)[:, None]
            * np.exp(1j * np.outer(optical, [1, -1]))
        )
        counts, _ = sample(z, rng)
        lo, hi = read_angle(counts)
        assert lo < WAIT * rates[0] < hi and lo - 1e-9 < predicted < hi + 1e-9
        records[name] = dict(
            seam=seam.tolist(),
            prediction=round(float(predicted), 9),
            counts=counts.tolist(),
            elapsed=[round(lo - 1e-10, 10), round(hi + 1e-10, 10)],
        )
    return dict(owners=owners, readings=records)


def experiment():
    det = Detector(Survey(4))
    modes = Modes(det)
    rng = np.random.default_rng(SEED)
    reflect(det.s, spoke(det.s.g, 0))
    x, y, d, j, write = instrument(det, modes, SOURCE, (5, 2, 1, 3))
    assert write == 4 and abs(x @ x - y @ y) < 1e-12
    assert abs(x[j] + y[j]) < 1e-12
    strength = np.exp(-d @ d / 2)
    # Full coherence at the two signs and two tangent positions. The last
    # four are the same phase sweep at half visibility (a full rank ticket).
    values = strength * np.outer([1, 0.5], np.array([1, 1j, -1, -1j]))
    counts, _ = sample(values, rng)
    events = marker(det, WAIT, [9])[9]
    clocks = [time_clock(det, modes, [x, y], a, events, rng) for a in CLOCKS]
    return dict(
        run=receipt(det.s),
        ldc=det.digests,
        N=N,
        seed=SEED,
        source=SOURCE,
        swap=write,
        dark_squares=[round(float(x @ x), 10), round(float(y @ y), 10)],
        overlap=round(float(strength), 10),
        source_counts=counts.tolist(),
        sender=429,
        tour=tours(det),
        receiver=9,
        events=events,
        clocks=clocks,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    text = json.dumps(experiment(), indent=1, allow_nan=False) + "\n"
    if args.verify:
        assert text == (HERE / "readings.json").read_text()
        print("Verified source and both clock comparisons.")
    else:
        print(text, end="")

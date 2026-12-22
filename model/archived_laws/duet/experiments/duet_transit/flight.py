"""An ordinary upper readiness question that can see the occupied memory."""

from hashlib import sha256
from pathlib import Path
from itertools import product

import numpy as np

from model.candidate_laws.duet.experiments.duet_paid import release, meter
from . import walk

BASE = Path(__file__).parent
PANELS = tuple(product((0, 4, 8), (256, 1536), (24, 192)))
BLOCK = 1024


def hands(sim):
    """Use the native instrument on its invariant upper sector. Check both prices."""
    assert sim.flying == 0 and sim.reserve2.tolist() == [
        6 + (j == 5) for j in range(20)
    ]
    assert np.all(sim.electric == 0) and np.all(sim.load == 1)
    assert np.allclose(abs(sim.hands[:, 4]), 1, rtol=0, atol=2e-14)
    assert sorted(i for face in sim.face_homes for i in face) == [
        i for i in range(20) for _ in range(3)
    ]

    def ordinary(h):
        levels, _ = sim.readiness_prices(h, sim.store_levels(h))
        p, (a, b) = sim.readiness_amplitudes(levels)
        assert p[3] == p[4] and abs(a[4]) ** 2 + b[4] ** 2 > 1 - 1e-14
        return np.array([a[4], b[4]], complex)

    empty, occupied = ordinary(0), ordinary(5)
    assert all(
        np.array_equal(ordinary(h), occupied if h == 5 else empty) for h in range(20)
    )
    return empty, occupied


def advance(signal, v, steps, inverse=False):
    """Columns are alternative inputs. Apply every reflection and exchange."""
    _, idx, _ = release.layout()
    v = v[:, :, None]

    def exchange(x):
        x[:, :3] = x[:, :3].reshape(60, -1)[idx]
        x[:, 4] *= -1

    x = signal.copy()
    for _ in range(steps):
        if inverse:
            exchange(x)
        x = 2 * v * np.sum(v * x, axis=1, keepdims=True) - x
        if not inverse:
            exchange(x)
    return x


def arms(split, steps):
    v = release.local_slots(np.zeros(20), split)
    initial = np.zeros((20, 5, 1))
    initial[5, :, 0] = v[5]
    midpoint = advance(initial, v, steps)
    q = np.sum(midpoint[:, :, 0] ** 2, axis=1)
    assert abs(q.sum() - 1) < 2e-10
    # The answer operators are diagonal on these 20 disjoint input columns.
    # No location is drawn. Propagate every column, then add amplitudes.
    columns = midpoint * np.eye(20)[:, None, :]
    outputs = []
    for inverse in (False, True):
        state = advance(columns, v, steps, inverse)
        if inverse:
            np.testing.assert_allclose(
                state.sum(axis=2), initial[:, :, 0], atol=3e-11, rtol=0
            )
        np.testing.assert_allclose(
            state.reshape(100, 20).T @ state.reshape(100, 20),
            np.diag(q),
            atol=2e-11,
            rtol=0,
        )
        outputs.append(state)
    return v, q / q.sum(), outputs


def observe(q, amps, shots, m, rng):
    """Resolve every local mark in a product of commuting stable face instruments."""
    empty, occupied = amps
    p0, p1 = abs(empty[0]) ** 2, abs(occupied[0]) ** 2
    factors = occupied / empty
    # Common empty amplitude omitted only after normalizing. Reads at distinct homes
    # commute, so group each home's replies in their own face order.
    ratios = np.ones((shots, 20), complex)
    total = np.ones(shots)
    bits = np.empty((shots, 20, m), np.uint8)
    for i, w in enumerate(q):
        other = total - w
        assert min(other) >= -1e-12
        before = ratios[:, i]
        for j in range(m):
            own = w * abs(before) ** 2
            probability = (p0 * other + p1 * own) / (other + own)
            ready = rng.random(shots) < probability
            bits[:, i, j] = ready
            before *= np.where(ready, factors[0], factors[1])
        total = other + w * abs(before) ** 2
    np.testing.assert_allclose(total, abs(ratios) ** 2 @ q, rtol=1e-11, atol=1e-13)
    return bits, ratios / np.sqrt(total)[:, None]


def detect(v, output, coeff, rng):
    wave = (coeff @ output.reshape(100, 20).T).reshape(-1, 20, 5)
    plus = v * np.sum(wave * v, axis=2, keepdims=True)
    mass = np.concatenate(
        [np.sum(abs(x) ** 2, axis=2) for x in (plus, wave - plus)], axis=1
    )
    assert np.max(abs(mass.sum(axis=1) - 1)) < 2e-9
    cumulative = np.cumsum(mass / mass.sum(axis=1, keepdims=True), axis=1)
    cumulative[:, -1] = 1.0
    return np.sum(cumulative <= rng.random((len(coeff), 1)), axis=1)


def panel(sim, index, split, steps, m, block):
    size = 2 * block if m else 64

    def stream(i):
        return np.random.default_rng([walk.SEED, index + 1, i])

    amps = hands(sim)
    v, q, outputs = arms(split, steps)
    # A reset has one half at 5. All hands are upper rays, and the face is
    # stable on every branch. Evaluate identical instruments in parallel.
    ready = np.full(20, abs(amps[0][0]) ** 2)
    ready[5] = abs(amps[1][0]) ** 2
    stationary = stream(1).random((size, 20, m)) < ready[None, :, None]
    marks, coeff = observe(q, amps, size, m, stream(2))
    if m:
        destinations = np.r_[
            detect(v, outputs[0], coeff[:block], stream(3)),
            detect(v, outputs[1], coeff[block:], stream(4)),
        ]
    else:
        destinations = detect(v, outputs[1], coeff, stream(4))
    answers = np.packbits(np.stack((stationary, marks), axis=1), axis=-1).tobytes()
    records = []
    rng = stream(5)
    opening = sim.reserve2.copy()
    for outcome in destinations:
        # Publish one trial at a time. Every branch starts with the same reserved
        # half and the two surveys leave the load, edge and upper rays unchanged.
        sim.debit()
        negative, h = divmod(int(outcome), 20)
        sim.deposit(h)
        path = meter.route(sim, h, 5, rng)
        release.seal(sim)
        assert np.array_equal(opening, sim.reserve2)
        records.append([h, negative, path])
    hands(sim)
    return [split, steps, m, sha256(answers).hexdigest(), records], answers


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    sim = walk.opening()
    # Continue on the same registers after replaying every paid comparison.
    walk.save_bytes(BASE / "walks.json.gz", release.encoded(walk.campaign(sim)))
    cases = PANELS + tuple(product((0, 4, 8), (256, 1536), (0,)))
    receipts = []
    marks = []
    for index, (s, t, m) in enumerate(cases):
        record, packed = panel(sim, index, s, t, m, BLOCK)
        receipts.append(record)
        marks.append(packed)
        print(index, s, t, m, flush=True)
    walk.save_bytes(BASE / "marks.bin.gz", b"".join(marks))
    walk.save_bytes(BASE / "flights.json.gz", release.encoded(receipts))


if __name__ == "__main__":
    save()

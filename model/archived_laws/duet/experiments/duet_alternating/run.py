"""Operate both paid signals, the local clock, and all closing transfers."""

from base64 import b64encode
from itertools import product
from pathlib import Path

import numpy as np

from model.candidate_laws.duet.experiments.duet_paid import meter, release
from model.candidate_laws.duet.experiments.duet_rate.execute import Rate
from model.candidate_laws.duet.experiments.duet_transit import flight, walk

BASE = Path(__file__).parent
PANELS = tuple(product((0, 16), (0, 4, 8), (0, 1)))
SEED = 2026122137
N = 16384
LIMIT = 4096
M = 524288


def opening(d, spare):
    sim = Rate(np.ones(20, int))
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6 + d)
    sim.reserve2[5] += spare
    sim.energy2 = sim.total()
    release.seal(sim)
    return sim


def ready(sim, home, held):
    """Price of one occupied booking iff the comparison changed sign."""
    assert np.all(sim.electric == 0) and np.all(sim.load == 1)
    assert abs(abs(sim.hands[home, 4]) - 1) < 2e-14
    assert any(home in face for face in sim.face_homes)
    levels, _ = sim.readiness_prices(home, sim.store_levels(home))
    levels = [(a + held / 2, b) for a, b in levels]
    probabilities, _ = sim.readiness_amplitudes(levels)
    return probabilities[4]


def calibration(d):
    # Stationary, no tag or in-flight price.
    rng = np.random.default_rng([SEED, d, 0])
    rows = []
    for spare in (0, 1):
        sim = opening(d, spare)
        values = rng.binomial(M, ready(sim, 5, 0), 32)
        rows.append(values.tolist())
        release.seal(sim)
    return rows


def exchange(x):
    y = x.copy()
    y[:, :3] = x[:, :3].ravel()[release.layout()[1]]
    y[:, 4] *= -1
    return y


def reflect(x, v):
    return 2 * v * np.sum(x * v, axis=1, keepdims=True) - x


def signs(x, y):
    # Compare one involution coherently before collecting the address.
    return np.concatenate([np.sum((x + sign * y) ** 2, axis=1) / 4 for sign in (1, -1)])


def table(v, x, limit):
    """For odd layers read S, for even layers read R. Advance both by SR."""
    assert limit > 0 and limit % 2 == 0
    np.testing.assert_allclose(reflect(x, v), x, atol=1e-14, rtol=0)
    out = np.zeros((limit + 1, 40))
    for j in range(1, limit, 2):
        rotated = reflect(x, v)
        x = exchange(rotated)
        out[j] = signs(x, rotated)
        out[j + 1] = signs(x, reflect(x, v))
    out[0, :20] = np.sum(x**2, axis=1)
    norms = out.sum(axis=1, keepdims=True)
    np.testing.assert_allclose(norms, 1, rtol=0, atol=1e-10)
    return out / norms


def delays(rng, count):
    # The first priority wins among 2k+1 exactly when the stop exceeds k.
    u = rng.random(count)
    n = 1 + np.searchsorted(1 - 1 / (2 * np.arange(1, LIMIT + 1) + 1), u, side="right")
    n[n > LIMIT] = 0
    return n


def choose(mass, rng):
    cdf = np.cumsum(mass, axis=1)
    np.testing.assert_allclose(cdf[:, -1], 1, atol=2e-10, rtol=0)
    cdf[:, -1] = 1
    return (cdf <= rng.random((len(mass), 1))).sum(axis=1)


def probes(posts):
    # The second sender gets no source setting. Its local operation can see
    # only each home's price including any occupied, charged booking there.
    result = []
    for who in range(21):
        v = release.local_slots(posts + (np.arange(20) == who), 0)
        x = np.zeros((20, 5, 1))
        x[5, :, 0] = v[5]
        y = flight.advance(x, v, 1536)
        mass = np.sum(y**2, axis=(1, 2))
        assert abs(mass.sum() - 1) < 1e-10
        result.append(mass / mass.sum())
    return np.array(result)


def encode(x):
    return b64encode(x.tobytes()).decode("ascii")


def book(sim):
    assert sim.flying == 0 and sim.reserve2[5] >= 8
    sim.reserve2[5] -= 2
    sim.flying = 2
    sim.check()
    sim.budget_check()


def close(sim, a, b, rng, buf):
    assert sim.flying == 2
    sim.flying -= 1
    sim.reserve2[a] += 1
    sim.deposit(b)
    for h in (a, b):
        for row in meter.route(sim, h, 5, rng):
            for x, y in row[4]:
                buf.append(2 * int(x == "ready") + int(y == "ready"))
    release.seal(sim)


def panel(index, d, s, mode, lookup, count=N):
    def stream(i):
        return np.random.default_rng([SEED, index + 1, i + 1])

    sim = opening(d, 2)
    original = sim.reserve2.copy()
    book(sim)
    prices = sim.reserve2 - 6
    v = release.local_slots(prices, s)
    initial = v * meter.spatial(mode)[:, None]
    outcomes = table(v, initial, LIMIT)
    n = delays(stream(0), count)
    changed, address = np.divmod(choose(outcomes[n], stream(1)), 20)
    rates = np.array([[ready(sim, h, c) for h in range(20)] for c in (0, 1)])
    clocks = stream(2).binomial(M, rates[changed, address])
    assert np.array_equal(prices, np.full(20, d))
    receiver = choose(lookup[np.where(changed, address, 20)], stream(3))
    # Resolve each identical opening in parallel, then apply the two deposits
    # and all ordinary transfers in order, preserving every refusal on the way.
    rng = stream(4)
    replies = bytearray()
    for a, b in zip(address, receiver, strict=True):
        if not sim.flying:
            book(sim)
        close(sim, int(a), int(b), rng, replies)
        assert np.array_equal(sim.reserve2, original)
    return [
        d,
        s,
        mode,
        encode(n.astype("<u2")),
        encode((20 * changed + address).astype("u1")),
        encode(clocks.astype("<u4")),
        encode(receiver.astype("u1")),
        b64encode(replies).decode("ascii"),
    ]


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    responses = {d: probes(np.full(20, d)) for d in (0, 16)}
    rows = []
    for j, (d, s, mode) in enumerate(PANELS):
        rows.append(panel(j, d, s, mode, responses[d]))
        print(j, d, s, mode, len(rows[-1][-1]), flush=True)
    data = [list(map(calibration, (0, 16))), rows]
    walk.save_bytes(BASE / "receipts.json.gz", release.encoded(data))


if __name__ == "__main__":
    save()

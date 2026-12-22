"""An independent uniform-mode reading with the same active clock gate."""

from base64 import b64encode
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import flight, walk
from model.candidate_laws.duet.experiments.duet_paid import meter, release

BASE = Path(__file__).parent
SEED = 2026122136
DELAYS = (1, 16, 65, 191, 347, 1024)
REPLIES = 192
SHOTS = 1536


def uniform(split, n):
    v = release.local_slots(np.zeros(20), split)
    initial = meter.spatial(0)[:, None] * v
    wave = flight.advance(initial[:, :, None], v, n)[:, :, 0]
    q = np.sum(wave**2, axis=1)
    np.testing.assert_allclose(q, np.full(20, 0.05), rtol=0, atol=2e-11)
    columns = wave[:, :, None] * np.eye(20)[:, None, :]
    return v, q / q.sum(), columns


def panel(sim, split, n, shots=SHOTS):
    def stream(i):
        return np.random.default_rng([SEED, split, n, i])

    amps = flight.hands(sim)
    v, q, columns = uniform(split, n)
    ready = np.full(20, abs(amps[0][0]) ** 2)
    ready[5] = abs(amps[1][0]) ** 2
    before = stream(1).random((shots, 20, REPLIES)) < ready[None, :, None]
    active, coeff = flight.observe(q, amps, shots, REPLIES, stream(2))
    output = flight.detect(v, columns, coeff, stream(3))
    pairs = np.stack((before, active), axis=1)
    digest = sha256(np.packbits(pairs, axis=-1).tobytes()).hexdigest()
    counts = b64encode(pairs.sum(axis=-1).astype("u1").tobytes()).decode("ascii")
    rng = stream(4)
    incoming = sim.reserve2.copy()
    records = []
    for result in output:
        sim.debit()
        negative, h = divmod(int(result), 20)
        sim.deposit(h)
        path = meter.route(sim, h, 5, rng)
        release.seal(sim)
        assert np.array_equal(incoming, sim.reserve2)
        records.append([h, negative, path])
    return [n, digest, counts, records]


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    sim = walk.opening()
    series = []
    for split in (0, 4, 8):
        series.append([panel(sim, split, n) for n in DELAYS])
        print(split, flush=True)
    walk.save_bytes(BASE / "rest.json.gz", release.encoded(series))


if __name__ == "__main__":
    save()

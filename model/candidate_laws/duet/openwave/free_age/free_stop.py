"""Free offers at a sharp traveller. Simulate the marginal seen at 4 and 7."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ..calorimeter import flight
from ..loop import move
from ...quantum.instrument import Branch

ARCHIVE = Path(__file__).with_name("free_stop.json.gz")
PIN = "f91f956dd9f6686a32dd691691afcee72f7bd93f01b7aed01250c16af72b57cc"
COPIES = 32768
SEED = 202612221025


def launch(q, sign, end=7):
    """The departure is the very first question of both 0 and 4."""
    load = np.ones(20, int)
    load[0] += sign
    load[end] -= sign
    sim = law.ExponentialRepair(load, *flight.apparatus()[0])
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    sim.reserve2.fill(6)
    sim.reserve2[0] = int(2 * q + 1)
    sim.reserve2[4] = 7
    sim.energy2 = sim.total()
    sim.check()
    return sim, move(sim, 0, 4, sign)


def started(q, sign, end=7, work=2):
    sim, op = launch(q, sign, end)
    row, reply = sim.compare(op, Branch((0, 0, work, 4)))
    assert row["outcome"] == "odd" and reply[-1]["home"] == 0
    assert sim.reserve2[0] == 6 and sim.reserve2[4] == 2 * q
    assert np.isclose(abs(sim.hands[0, 4]), 1)
    assert np.linalg.norm(sim.hands[4, 3:]) < 1e-12
    return sim, reply


def sample(q, sign):
    """One step per question at 4. No inverse, fitted frequency or tag model."""
    sim, _ = started(q, sign)
    rng = np.random.default_rng([SEED, q, sign + 1])
    # In this interval only 4 can be outside the upper block or above the floor.
    chance, (yes, no) = sim.readiness_amplitudes(sim.store_levels(4))
    d = sim.readiness_amplitudes(sim.store_levels(7))[0][4]
    hands = np.tile(sim.hands[4], (COPIES, 1))
    live = np.arange(COPIES)
    ticks = np.zeros(COPIES, int)
    words = []
    n = 0
    while len(live):
        n += 1
        # All 165 weights at 4. The first two load arms each have 13
        # slots per setting. Group the six outward payment slots next.
        slots = rng.integers(165, size=len(live))
        own = (abs(hands) ** 2) @ chance
        ready = rng.random(len(live)) < own
        partner = rng.random(len(live)) < d
        hands *= np.where(ready[:, None], yes, no)
        hands /= np.linalg.norm(hands, axis=1)[:, None]
        ticks[live] += ready
        stop = ready & partner & (slots < (58 if q > 3 else 52))
        k = ticks[live[stop]]
        slot = slots[stop]
        # 0,1 strict to 7. 2,3 load with 0. 4 outward half.
        outcome = np.minimum(4, slot // 13)
        answer = np.full(len(k), -1)
        for setting in (0, 1):
            select = outcome == setting
            if not select.any():
                continue
            # At blank strict on 4-7 the other hand is upper. The strict
            # sign acts as identity and the moving hand alone is needed.
            turn = law.pulse(0, (2 * setting - 1) * np.pi / 6)
            arrival = hands[stop][select] @ turn.T
            # Perform the noisy work detector before the sharp analyser.
            energy = abs(arrival) ** 2
            work = np.stack(
                [energy[:, law.GROUP == g].sum(1) for g in law.LEVELS], axis=1
            )
            work = (1 - law.STRENGTH) / 3 + law.STRENGTH * work
            idx = (rng.random((len(work), 1)) > work.cumsum(1)[:, :2]).sum(1)
            match = law.GROUP[None, :] == np.asarray(law.LEVELS)[idx, None]
            arrival *= np.sqrt((1 - law.STRENGTH) / 3 + law.STRENGTH * match)
            arrival /= np.linalg.norm(arrival, axis=1)[:, None]
            probs = abs(arrival @ law.basis(7).conj()) ** 2
            tags = (rng.random((len(probs), 1)) > probs.cumsum(1)[:, :4]).sum(1)
            assert (tags < 4).all()
            answer[select] = tags
        if len(k):
            words.append(np.stack((k, n - k, outcome, answer), axis=1))
        live = live[~stop]
        hands = hands[~stop]
    cells = Counter(map(tuple, np.concatenate(words).tolist()))
    return [[*key, num] for key, num in sorted(cells.items())]


def generate():
    rows = [[q, s, sample(q, s)] for q in (3, 19) for s in (-1, 1)]
    packed = json.dumps(rows, separators=(",", ":")).encode()
    print(sha256(packed).hexdigest(), len(packed))
    if not ARCHIVE.exists():
        with ARCHIVE.open("xb") as f:
            f.write(gzip.compress(packed, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == packed


def read():
    raw = gzip.decompress(ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == PIN
    rows = json.loads(raw)
    assert [(q, s) for q, s, _ in rows] == [(q, s) for q in (3, 19) for s in (-1, 1)]
    for q, s, records in rows:
        assert sum(r[-1] for r in records) == COPIES
        assert all(
            k >= 1
            and w >= 0
            and 0 <= o <= (3 if q == 3 else 4)
            and (t in range(4) if o < 2 else t == -1)
            and c > 0
            for k, w, o, t, c in records
        )
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1:] == ["--regenerate"]:
        generate()
    else:
        print([(q, s, len(cells)) for q, s, cells in read()])

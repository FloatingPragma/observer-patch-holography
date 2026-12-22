"""Fresh funded follow-up. Every clock sweep precedes a real paid step."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet.experiments.duet_paid import meter, release
from model.candidate_laws.duet.experiments.duet_transit import walk
from . import read, run

BASE = Path(__file__).parent
M = 12288
SEED = 2026122138


def meter_record(row):
    # Debit and credit are recoverable from the two addresses. The readout
    # bits in each pair follow the ascending actor order of Duet.
    return [row[2], [2 * int(x == "ready") + int(y == "ready") for x, y in row[4]]]


def count_triggers(data):
    samples, rows = json.loads(data)
    thresholds = [read.instrument(x)["cut"] * read.M for x in samples]
    return [
        int(np.sum(read.parse(row)[2] < thresholds[i // 6]))
        for i, row in enumerate(rows)
    ]


def panel(index, d, count):
    adj = release.layout()[0]
    distance = meter.distances(5)
    bank = min(distance, key=lambda i: (-distance[i], i))
    sim = run.opening(d, 0)
    sim.reserve2[bank] += 1
    sim.energy2 = sim.total()
    release.seal(sim)
    initial = sim.reserve2.copy()
    p = run.ready(sim, 5, 0)
    q = run.ready(sim, bank, 0)
    assert all(
        abs(run.ready(sim, h, 0) - (q if h == bank else p)) < 1e-14 for h in range(20)
    )
    streams = [np.random.default_rng([SEED, index, j]) for j in range(3)]
    choice, answer, gate = streams
    totals = np.zeros(20, np.int64)
    digest = sha256()
    journeys = []
    for _ in range(count):
        at = bank
        paid = []
        while at != 5:
            assert sim.reserve2[at] == 7 + d
            rates = np.full(20, p)
            rates[at] = q
            sweep = answer.binomial(M, rates)
            digest.update(sweep.astype("<u2").tobytes())
            totals += sweep
            other = int(choice.choice(adj[at]))
            paid.append(
                meter_record(release.contact(sim, "transferred", at, other, gate))
            )
            at = other
        refund = [meter_record(r) for r in meter.route(sim, 5, bank, gate)]
        release.seal(sim)
        assert np.array_equal(initial, sim.reserve2)
        journeys.append([paid, refund])
    return [bank, totals.tolist(), digest.hexdigest(), journeys]


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    raw = gzip.decompress((BASE / "receipts.json.gz").read_bytes())
    counts = count_triggers(raw)
    assert len(counts) == 12
    rows = []
    for i, n in enumerate(counts):
        rows.append(panel(i, 16 * (i // 6), n))
        print(i, n, sum(len(t[0]) for t in rows[-1][-1]), flush=True)
    data = [sha256(raw).hexdigest(), rows]
    walk.save_bytes(BASE / "returns.json.gz", release.encoded(data))


if __name__ == "__main__":
    save()

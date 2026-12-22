"""One funded history. Compare the visits with the return witnesses of Duet."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet.openwave.radar import forced
from model.candidate_laws.duet.experiments.duet_paid import read, release
from model.candidate_laws.duet.experiments.duet_rate.execute import Rate

BASE = Path(__file__).parent
SEED = 2026122135
WALKS = 2048


def opening():
    sim = Rate(np.ones(20, int))
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    sim.reserve2[5] += 1
    sim.energy2 = sim.total()
    release.seal(sim)
    assert sim.energy2 == 121
    return sim


def campaign(sim, count=WALKS):
    adj = release.layout()[0]
    rng = np.random.default_rng([SEED, 0])
    records = []
    for _ in range(count):
        at = 5
        rows = []
        while True:
            nxt = int(rng.choice(adj[at]))
            rows.append(release.contact(sim, "transferred", at, nxt, rng))
            at = nxt
            if at == 5:
                break
        release.seal(sim)
        records.append(rows)
    return records


def visits(rows):
    for trip in rows:
        at = 5
        seen = set()
        assert len(trip) >= 2
        for n, (kind, h, j, prior, answers, after) in enumerate(trip):
            assert kind == "transferred" and at == h and h != j and 0 <= j < 20
            assert (j == 5) == (n == len(trip) - 1)
            assert prior == [1, 1, 6 + int(h < j), 6 + int(h > j), 0]
            assert after == [1, 1, 6 + int(h > j), 6 + int(h < j), 0]
            read.approved(answers)
            seen.add(j)
            at = j
        yield seen - {5}


def recover(unordered):
    """Only sets, stable addresses and a degree bound enter the deduction."""
    reports = [(j, {5} | set(homes)) for j, homes in enumerate(unordered, 1)]
    graph, proof = forced.force(reports)
    if len(proof) != 30:
        raise ValueError(f"Visit lists fix only {len(proof)} contacts")
    assert all(len(s) == 3 for s in graph)
    assert all(forced.admits(graph, names) for _, names in reports)
    witness = {row[0] for row in proof}
    assert forced.force([reports[n - 1] for n in sorted(witness)])[0] == graph
    lo, hi = 0, len(reports)
    while hi > lo + 1:
        mid = (lo + hi) // 2
        if len(forced.force(reports[:mid])[1]) == 30:
            hi = mid
        else:
            lo = mid
    graph, proof = forced.force(reports[:hi])
    return dict(
        neighbours=[sorted(s) for s in graph],
        witnesses=proof,
        first=hi,
        previous=len(forced.force(reports[:lo])[1]),
    )


def report():
    raw = gzip.decompress((BASE / "walks.json.gz").read_bytes())
    rows = json.loads(raw)
    assert len(rows) == WALKS
    recovered = recover(list(visits(rows)))
    # Ordered contacts were withheld. Check them after solving.
    assert all(t[2] in recovered["neighbours"][t[1]] for trip in rows for t in trip)
    return dict(
        sha256=sha256(raw).hexdigest(),
        payments=sum(map(len, rows)),
        waits=sum(len(r[4]) - 1 for trip in rows for r in trip),
        **recovered,
    )


def save_bytes(path, data):
    if path.exists():
        if gzip.decompress(path.read_bytes()) != data:
            raise ValueError(f"Changed record {path.name}")
    else:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    print(path.name, len(data), sha256(data).hexdigest(), flush=True)


def save_result(path, result):
    result = json.loads(json.dumps(result, allow_nan=False))
    if path.exists():
        read.compare(result, json.loads(path.read_bytes()))
    else:
        with path.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")


def save():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    save_bytes(BASE / "walks.json.gz", release.encoded(campaign(opening())))
    result = report()
    save_result(BASE / "map.json", result)
    print(result["first"], result["previous"], result["payments"], result["waits"])


if __name__ == "__main__":
    save()

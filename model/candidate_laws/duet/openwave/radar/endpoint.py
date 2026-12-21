"""Read the sender's full clock and the first remote departures on four fixed streams."""

from collections import Counter, deque
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from . import generate as gen

OUT = Path(__file__).with_suffix(".json")


def targets(home):
    """Antipode and least named two-step witness on the same contact map."""
    pairs = gen.opening(home).mesh.pair.tolist()
    seen = layer = {home}
    for k in range(1, 6):
        layer = {u + v - h for u, v in pairs for h in layer.intersection((u, v))} - seen
        seen = seen | layer
        if k == 2:
            near = min(layer)
    (far,) = layer
    assert len(seen) == 20
    return far, near


def lists(home, trial):
    """Join each directed transfer by its occurrence number on both participants' lists."""
    draw, _, ready, moves, destinations = trial
    _, group, kind, side = gen.table()
    reserve = np.flatnonzero(kind[draw] == "reserve")
    offers = draw[reserve]
    send = group[offers, side[offers]]
    take = group[offers, 1 - side[offers]]
    allowed = ready[reserve, :2].all(axis=1)
    paid = np.zeros(len(draw), bool)
    paid[moves] = True
    np.testing.assert_array_equal(take[paid[reserve]], destinations)

    # Local conservation verifies each outgoing payment, including every nonpayment.
    tickets = []
    for h in range(20):
        idx = (send == h) | (take == h)
        here = paid[reserve[idx]]
        outgoing = send[idx] == h
        changes = np.where(outgoing, -1, 1) * here
        before = int(home == h) + np.cumsum(changes) - changes
        assert np.isin(before, (0, 1)).all() and changes.sum() == 0
        assert np.array_equal(here & outgoing, allowed[idx] & outgoing & (before == 1))
        pairs = zip(send[idx][here].tolist(), take[idx][here].tolist(), strict=True)
        number = Counter()
        tape = deque()
        for pair in pairs:
            number[pair] += 1
            tape.append((*pair, number[pair]))
        tickets.append(tape)

    # Count through each payment in the sender's local list. Also recover the old
    # restricted load/face counters for a check on each interval.
    index, slot = np.nonzero(group[draw] == home)
    ticks = ready[index, slot]
    load = kind[draw[index]] == "load"
    face = kind[draw[index]] == "face"
    stamps = np.cumsum(
        np.column_stack(
            [ticks, np.ones_like(ticks), load, face, ticks & (load | face)]
        ),
        axis=0,
    )
    assert ticks[paid[index]].all()
    return tickets, deque(stamps[paid[index]])


def decode(home, trial, reference):
    far, near = targets(home)
    tickets, clock = lists(home, trial)

    def follow(h):
        transfer = tickets[h].popleft()
        sender, peer, _ = transfer
        assert sender == h and tickets[peer].popleft() == transfer
        return peer

    rows, controls = [], []
    for archived, original_counts, _ in reference:
        start = clock.popleft()
        h = follow(home)
        path = []
        first = {}
        while h != home:
            path.append(h)
            peer = follow(h)
            first.setdefault(h, peer)
            h = peer
        ticks, questions, *restricted = (clock.popleft() - start).tolist()
        assert path == archived and restricted == original_counts
        assert 1 <= ticks <= questions
        # Both payment questions are ready. The list difference still includes receipt.
        rows.append([home, far, first.get(far, -1), path[-1], ticks - 1, questions - 1])
        controls.append([near, first.get(near, -1)])
    assert not any(tickets) and not clock
    return rows, controls


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    raw = gzip.decompress(OUT.with_name("records.json.gz").read_bytes())
    digest = sha256(raw).hexdigest()
    assert (
        digest
        == json.loads(OUT.with_name("paired.json").read_text())["uncompressed_sha256"]
    )
    rows, near = [], []
    for k, run in enumerate(json.loads(raw)):
        home = gen.STARTS[k]
        assert run["seed"] == gen.SEED + k and run["home"] == home
        reference = run["records"]
        trial = gen.project(home, run["seed"])
        batch, control = decode(home, trial, reference)
        assert len(batch) == gen.RUNS and gen.counters(*trial, home) == reference
        assert gen.replay(home, *trial) == (reference[0], run["native"])
        rows.extend(batch)
        near.extend(control)
    assert len(rows) == len(near) == 512
    return dict(uncompressed_sha256=digest, rows=rows, near=near)


def verify():
    result = collect()
    if result != json.loads(OUT.read_text()):
        raise ValueError("Return endpoints or sender clocks changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        record = collect()
        entries = []
        for key, value in record.items():
            data = (
                "[\n    " + ",\n    ".join(map(json.dumps, value)) + "\n  ]"
                if isinstance(value, list)
                else json.dumps(value)
            )
            entries.append(json.dumps(key) + ": " + data)
        OUT.write_text("{\n  " + ",\n  ".join(entries) + "\n}\n")
    else:
        print(len(verify()["rows"]), "returns checked")

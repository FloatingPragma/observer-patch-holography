"""Round trips assembled from payment reports in individual clock order."""

from collections import Counter, defaultdict
from dataclasses import dataclass
import gzip
from hashlib import sha256
import json
from math import exp, log, sqrt

import numpy as np

from model.candidate_laws.duet.openwave.row_04 import pulse

from . import candidate, flight


@dataclass(frozen=True)
class Mark:
    home: int
    tick: int
    loads: int
    faces: int


@dataclass(frozen=True)
class Trip:
    route: tuple
    # Number of ready load marks plus one outgoing transfer at each holder.
    dwell: tuple
    faces: int
    loads: int


def receipts(rows):
    """Generate local stamps while processing a legal order of the reports."""
    clocks = [[0, 0, 0] for _ in range(20)]
    copies = [set() for _ in clocks]
    neighbours = [set() for _ in clocks]
    for kind, homes, bits, before, after in rows:
        for h, bit in zip(homes, bits, strict=True):
            if bit:
                clocks[h][0] += 1
                if kind == "load":
                    clocks[h][1] += 1
                if kind == "face":
                    clocks[h][2] += 1
        if kind == "load":
            a, b = homes
            neighbours[a].add(b)
            neighbours[b].add(a)
        if before == after:
            continue
        assert (
            kind == "reserve"
            and sorted(before) == [6, 7]
            and before == after[::-1]
            and all(bits)
        )
        a, b = homes if before[0] == 7 else homes[::-1]
        entry = (Mark(a, *clocks[a]), Mark(b, *clocks[b]))
        for h in homes:
            copies[h].add(entry)

    # Supplied publication on observed load links, after the measurement.
    # No duration is attributed to these exchanges.
    for _ in range(19):
        updated = [
            own.union(*(copies[h] for h in neighbours[i]))
            for i, own in enumerate(copies)
        ]
        if updated == copies:
            break
        copies = updated
    assert all(c == copies[0] for c in copies)
    return copies[0], neighbours


def ordered(delivered, origin):
    """No proposal number or time outside the home records enters the join."""
    pending = defaultdict(list)
    for out, inc in delivered:
        pending[out.home].append((out, inc))
    for queue in pending.values():
        queue.sort(key=lambda t: -t[0].tick)
    here = origin
    arrival = None
    while pending[here]:
        out, inc = pending[here].pop()
        if arrival is not None:
            assert out.tick > arrival.tick and out.loads >= arrival.loads
        yield out, inc
        here, arrival = inc.home, inc
    assert not any(pending.values())


def excursions(delivered, origin):
    departures = {}
    route = [origin]
    dwell = []
    trips = []
    arrival = None
    for out, inc in ordered(delivered, origin):
        here = out.home
        if arrival is not None:
            dwell.append(out.loads - arrival.loads + 1)
        departures[here] = (len(route) - 1, out)
        route.append(inc.home)
        if inc.home in departures:
            start, launch = departures.pop(inc.home)
            trips.append(
                Trip(
                    tuple(route[start:]),
                    tuple(dwell[start:]),
                    inc.faces - launch.faces,
                    inc.loads - launch.loads,
                )
            )
        arrival = inc
    assert len(route) == len(delivered) + 1
    assert all(len(t.dwell) == len(t.route) - 2 and t.dwell for t in trips)
    return trips


def archive():
    """Duet's separate archived pulse has its own termination rule."""
    data = pulse.ARCHIVE.read_bytes()
    if sha256(data).hexdigest() != pulse.ARCHIVE_HASH:
        raise ValueError("Archived pulse changed")
    journal = json.loads(gzip.decompress(data))["actual"]["journal"]
    assert sha256(flight.encode(journal)).hexdigest() == pulse.JOURNAL_HASH
    rows = (
        (
            r["kind"],
            r["homes"],
            [x["answer"] == "ready" for x in r["quantum"]],
            r["before"]["reserve2"],
            r["after"]["reserve2"],
        )
        for r in journal
    )
    return receipts(rows)


def packet(directory, run):
    raw = gzip.decompress(
        (directory / run["law"] / f"{run['seed']}.json.gz").read_bytes()
    )
    if sha256(raw).hexdigest() != run["sha256"]:
        raise ValueError("Echo digest mismatch")
    rows = json.loads(raw)
    assert len(rows) == run["contacts"]
    return rows


def observed(rows):
    return receipts((r[0], r[3], r[4], r[6], r[7]) for r in rows)


def replay(directory, run, control=None):
    """Independent check of every draw on the invariant upper block.

    Recompute the address, orientation, each gate and readiness answer,
    ledger, transfer, clock and every trip. Only the mesh is shared.
    """
    shared = run["law"] == candidate.NAME or control is not None
    cover = control is None and run["arm"] == "cover"
    empty = control is None and run["arm"] == "empty"
    rng = np.random.default_rng(run["seed"])
    mesh = flight.layout()[0]
    faces = {
        int(c): sorted(int(h) for h in set(mesh.pair[idx].flatten()))
        for corners, indices, _ in mesh.rings
        for c, idx in zip(corners, indices, strict=True)
    }
    here = None if empty else run["origin"]
    rows = packet(directory, run)
    moves = []
    clocks = np.zeros((20, 3), dtype=int)
    for index, data in enumerate(rows):
        kind, addr, direction, homes, bits, mask, before, after, action = data[:9]
        assert len(data) == 9 + int(control is not None)
        draw = rng.random()
        assert kind == (
            "load" if draw < 0.65 else ("face" if draw < 0.90 else "reserve")
        )
        assert addr == rng.integers(12 if kind == "face" else 30)
        assert direction == rng.integers(5 if kind == "face" else 2)
        assert homes == (faces[addr] if kind == "face" else mesh.pair[addr].tolist())
        assert before == [6 + int(h == here) for h in homes]
        if shared:
            cap = -32 * log(max(1.0e-300, rng.random()))
        for h, bit, admitted in zip(homes, bits, mask, strict=True):
            occupied = int(h == here)
            assert admitted is (bool(occupied < cap) if shared else None)
            price = 3 if shared else 3 + occupied / 2
            ready = rng.random() < exp(((3 + sqrt(5)) / 2 - price) / 16)
            assert bit is bool(ready and admitted is not False)
            if bit:
                clocks[h, 0] += 1
                clocks[h, 1] += int(kind == "load")
                clocks[h, 2] += int(kind == "face")
        if not all(bits):
            assert action == "waiting"
        elif (
            kind == "reserve"
            and homes[direction] == here
            and control is not None
            and control.held(clocks[here, 1])
        ):
            assert action == "held"
        elif kind == "reserve" and homes[direction] == here:
            assert action == "transferred"
            new = homes[1 - direction]
            moves.append(
                (Mark(here, *map(int, clocks[here])), Mark(new, *map(int, clocks[new])))
            )
            here = new
            if len(moves) == 48 and control is None and not cover:
                assert index + 1 == len(rows)
        else:
            assert (
                action
                == dict(load="quiet", face="stable", reserve="empty_reserve")[kind]
            )
        assert after == [6 + int(h == here) for h in homes]
        if control is not None:
            control.verify(data[9], action, clocks, moves, index + 1 == len(rows))
    if cover:
        # Find the required last receipt without the forward stop counters.
        path = [run["origin"]] + [receiver.home for _, receiver in moves]
        visited = max(path.index(h) for h in range(20))
        ends = [path.index(path[i], i + 1) for i in range(48)]
        assert len(moves) == max(path.index(path[0], visited), *ends)
        assert rows[-1][8] == "transferred"
    elif control is None:
        assert len(moves) == (0 if empty else 48) and (not empty or len(rows) == 2048)
    reports, neighbours = observed(rows)
    assert set(moves) == reports
    # A separate forward scan scores every first return, including nested trips.
    audited = []
    for i, (start, _) in enumerate(moves):
        counts = []
        for j in range(i + 1, len(moves)):
            sender, receiver = moves[j]
            counts.append(sender.loads - moves[j - 1][1].loads + 1)
            if receiver.home == start.home:
                path = (start.home,) + tuple(m[1].home for m in moves[i : j + 1])
                audited.append(
                    Trip(
                        path,
                        tuple(counts),
                        receiver.faces - start.faces,
                        receiver.loads - start.loads,
                    )
                )
                break
    assert Counter(audited) == Counter(excursions(reports, run["origin"]))
    return len(rows)

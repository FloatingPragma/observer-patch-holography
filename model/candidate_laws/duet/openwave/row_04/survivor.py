"""Seeded free release and observer audit. See SURVIVOR.md."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from math import exp, log
from pathlib import Path

import numpy as np

from ... import candidate as duet
from ...receipts import same

SEED = 21122026
MOVES = 40
RECEIPT = Path(__file__).with_suffix(".json")
ARCHIVE = RECEIPT.with_suffix(".json.gz")


def opening():
    loads = np.ones(20, int)
    loads[[0, 1, 13]] = [2, 0, 2]
    law = duet.ExponentialRepair(loads, *duet.graph())
    assert np.all(law.reserve2 == 38) and not law.electric.any()
    assert np.all(law.hands == duet.OPENING)
    return law


def generate():
    """The stop monitor observes every event but never affects the proposal or detector."""
    law = opening()
    rng = np.random.default_rng(SEED)
    rows = []
    last = {}
    clock = [0] * 20
    seen = set()
    handoffs = 0
    while handoffs < MOVES:
        event = duet.proposal(rng, law)
        homes = law.actors(event)
        row, reports = law.compare(event, rng)
        parents = sorted({last[h] for h in homes if h in last})
        for h, q in zip(homes, reports[: len(homes)], strict=True):
            assert h == q["home"] and q["kind"] == "readiness"
            clock[h] += q["answer"] == "ready"
            last[h] = len(rows)
        row.update(homes=homes, parents=parents, ticks=[clock[h] for h in homes], reports=reports)
        rows.append(row)
        if row["outcome"] == "strict" or seen.intersection(homes):
            seen.update(homes)
            if row["outcome"] == "odd" and 2 in row["before"]["load"]:
                handoffs += row["before"]["load"] != row["after"]["load"]
    return rows


def encode(value):
    return json.dumps(value, separators=(",", ":"), sort_keys=True, allow_nan=False).encode()


def audit(rows):
    """Check contact keys, predecessor order, local accounts and answer labels."""
    law = opening()
    streams = [[] for _ in range(20)]
    tick = [0] * 20
    linked = []
    labels = dict(readiness=["ready", "wait"], work=duet.LEVELS, phase=range(5))
    counts = Counter()
    for key, row in enumerate(rows):
        event = duet.Opportunity(row["kind"], row["index"], row["choice"])
        homes = row["homes"]
        assert tuple(homes) == law.actors(event)
        assert event.choice in range(5 if event.kind == "face" else 2)
        assert row["parents"] == sorted({streams[h][-1] for h in homes if streams[h]})
        linked.append(row["outcome"] == "strict" or any(linked[p] for p in row["parents"]))
        assert row["before"] == law.snapshot(event)
        reports = row["reports"]
        ready = True
        for h, report in zip(homes, reports[: len(homes)], strict=True):
            assert report["kind"] == "readiness" and report["home"] == h
            assert report["store_levels"] == list(map(list, law.store_levels(h)))
            active = report["answer"] == "ready"
            ready &= active
            tick[h] += active
            streams[h].append(key)
        assert row["ticks"] == [tick[h] for h in homes]
        if ready:
            physical = law.apply(event)
            assert row["outcome"] == physical["outcome"] and row["after"] == physical["after"]
        else:
            assert row["outcome"] == "waiting" and row["before"] == row["after"]
        readers = [
            h
            for i, h in enumerate(homes)
            if row["before"]["load"][i] != 1 and row["after"]["load"][i] == 1
        ]
        assert [(q["kind"], q["home"]) for q in reports[len(homes) :]] == [
            (kind, h) for kind in ("work", "phase") for h in readers
        ]
        for q in reports:
            kind, h = q["kind"], q["home"]
            counts[kind] += 1
            if kind == "work":
                assert q["store_levels"] == [list(law.store_levels(h)[i]) for i in duet.LEVELS]
            if kind == "phase":
                assert q["analyser"] == "native"
            p = q["probabilities"]
            assert len(p) == len(labels[kind]) and abs(sum(p) - 1) < 1e-12 and min(p) >= 0
            assert p[labels[kind].index(q["answer"])] > 0
    assert sorted(law.load) == [1] * 19 + [2]
    return law, streams, linked, dict(ticks=tick, readouts=dict(counts))


def deliver(law, streams, size):
    """Union immutable packets by their dictionary keys. Retain all first-arrival counts."""
    adj = law.divergence @ law.divergence.T < 0
    pages = [sum(1 << key for key in stream) for stream in streams]
    counts = [[p.bit_count() for p in pages]]
    while min(counts[-1]) < size:
        old = pages.copy()
        for i in range(20):
            for j in np.flatnonzero(adj[i]):
                pages[i] |= old[j]
        assert pages != old
        counts.append([p.bit_count() for p in pages])
    assert all(p == (1 << size) - 1 for p in pages)
    return dict(recipients=len(pages), versions=len(counts) - 1, cumulative_counts=counts)


def follow(rows, streams, origin, load):
    """Read a line from its opening using only each holder's local stream and shared contacts."""
    home, start = origin, 0
    moves, visits = [], []
    while True:
        for key in streams[home][start:]:
            row = rows[key]
            i = row["homes"].index(home)
            assert row["before"]["load"][i] == load
            visits.append((key, i))
            if row["after"]["load"][i] == load:
                continue
            if row["outcome"] == "strict":
                return moves, visits, key
            assert row["outcome"] == "odd" and row["after"]["load"][1 - i] == load
            moves.append(key)
            home = row["homes"][1 - i]
            start = streams[home].index(key) + 1
            break
        else:
            return moves, visits, None


def leg(row):
    i = row["before"]["load"].index(2)
    homes, ticks = row["homes"], row["ticks"]
    cost = sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])
    old, new = row["before"]["electric"][0], row["after"]["electric"][0]
    assert new - old == 2 * i - 1
    assert cost == 2 * (new**2 - old**2)
    assert cost % 4 == 2
    return [homes[i], ticks[i], homes[1 - i], ticks[1 - i], cost // 2]


def memory(rows, visits, counted):
    """Score local replies after the first counted exchange against an arrival reset."""
    law = opening()
    hand = duet.OPENING.copy()
    reset = None
    answers = ready = 0
    delta = upper = flat = 0.0
    for key, i in visits:
        row = rows[key]
        h = row["homes"][i]
        law.reserve2[h] = row["before"]["reserve2"][i]
        rates, amps = law.readiness_amplitudes(law.store_levels(h))
        report = row["reports"][i]
        yes = report["answer"] == "ready"
        prob = float(abs(hand) ** 2 @ rates)
        assert abs(prob - report["probabilities"][0]) < 1e-10
        if reset is not None:
            alt = float(abs(reset) ** 2 @ rates)
            p = exp(-duet.BETA * (law.reserve2[h] / 2 - duet.GAMMA))
            uniform = float(rates[:3].mean())
            likelihood = prob if yes else 1 - prob
            delta += log(likelihood / (alt if yes else 1 - alt))
            upper += log(likelihood / (p if yes else 1 - p))
            flat += log(likelihood / (uniform if yes else 1 - uniform))
            answers += 1
            ready += yes

        def step(ray):
            ray = ray * amps[int(not yes)]
            if row["outcome"] in ("quiet", "odd"):
                turn = duet.pulse(row["port"], row["angle"])
                ray = (turn if i == 0 else turn.conj().T) @ ray
                if row["before"]["load"] != row["after"]["load"]:
                    e = row["before"]["electric"][0]
                    charges = np.array([1 / 3] * 3 + [-1 / 2] * 2)
                    ray *= np.exp(1j * (1 - 2 * i) * e * charges / 3)
            return ray / np.linalg.norm(ray)

        hand = step(hand)
        if key in counted:
            reset = duet.OPENING.copy()
        elif reset is not None:
            reset = step(reset)
    return dict(
        questions=answers,
        ready=ready,
        versus_reset_nats=delta,
        versus_upper_nats=upper,
        versus_uniform_triplet_nats=flat,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    compressed = ARCHIVE.read_bytes()
    payload = gzip.decompress(compressed)
    rows = json.loads(payload)
    law, streams, linked, clocks = audit(rows)
    delivery = deliver(law, streams, len(rows))
    traces = {h: follow(rows, streams, h, 2) for h in (0, 13)}
    (survivor,) = [h for h in traces if traces[h][2] is None]
    (cancelled,) = [h for h in traces if traces[h][2] is not None]
    vacancy, _, strict = follow(rows, streams, 1, 0)
    lost, _, other = traces[cancelled]
    assert strict is not None and strict == other
    moves, visits, _ = traces[survivor]
    transfer = vacancy + moves + lost
    assert sorted(transfer) == [
        i
        for i, r in enumerate(rows)
        if r["outcome"] == "odd" and r["before"]["load"] != r["after"]["load"]
    ]
    counted = [key for key in moves if linked[key]]
    assert len(counted) == MOVES and counted == moves[-MOVES:] and counted[-1] == len(rows) - 1
    route = [leg(rows[k]) for k in counted]
    assert route[-1][2] == int(np.argmax(law.load))
    assert all(x[2] == y[0] and x[3] < y[1] for x, y in zip(route, route[1:]))
    shared = [
        row["homes"] for row in rows if row["outcome"] == "quiet" and row["before"]["load"] == [2, 2]
    ]
    cut = rows[strict]
    return dict(
        seed=SEED,
        archive_sha256=sha256(compressed).hexdigest(),
        journal_sha256=sha256(payload).hexdigest(),
        proposals=len(rows),
        outcomes=dict(Counter(r["outcome"] for r in rows)),
        clocks=clocks,
        delivery=delivery,
        cancellation=dict(
            double_origin=cancelled,
            double_moves=len(lost),
            vacancy_moves=len(vacancy),
            homes=cut["homes"],
            ticks=cut["ticks"],
            incoming=cut["before"],
            outgoing=cut["after"],
        ),
        survivor_origin=survivor,
        all_survivor_moves=len(moves),
        quiet_double_contacts=shared,
        counted_homes=len({h for r in route for h in (r[0], r[2])}),
        route_columns=["sender", "tick_out", "receiver", "tick_in", "work_paid"],
        counted_route=route,
        memory=memory(rows, visits, set(counted)),
    )


def verify():
    actual = collect()
    if not same(actual, json.loads(RECEIPT.read_text())):
        raise ValueError("Survivor record changed")
    return actual


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="Regenerate archive and receipt")
    mode.add_argument("--replay", action="store_true", help="Regenerate and compare every proposal")
    args = parser.parse_args()
    if args.write:
        ARCHIVE.write_bytes(gzip.compress(encode(generate()), compresslevel=6, mtime=0))
        RECEIPT.write_text(json.dumps(collect(), indent=2) + "\n")
    result = verify()
    if args.replay:
        replay = json.loads(encode(generate()))
        stored = json.loads(gzip.decompress(ARCHIVE.read_bytes()))
        assert same(replay, stored)
    print(json.dumps(result, indent=2))

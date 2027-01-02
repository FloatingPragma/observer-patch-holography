"""Read the whole Level 0 opening before predicting each single release."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

BASE = Path(__file__).resolve().parent
DATA = BASE.parent / "charge/coverage/signed_exits"
N = 38
SITES = range(N)
GATES = (0, 1, 7)


def read(file, digest):
    raw = (DATA / file).read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(decompress(raw))


def name(i):
    return [str(i // 2), i % 2]


def local(opening):
    """Recover the roster and the two-unit response without a flight record."""
    edges = {}
    witnesses = []
    for u, rows in enumerate(opening):
        total = rows[0]["stock"]
        assert total == 4 and rows[0]["owner"] == name(u)
        for j, row in enumerate(rows[1:], 1):
            if row["kind"] == "credit":
                total += 1
                continue
            assert row["kind"] == "debit"
            if (
                total == 2
                and rows[j - 1]["kind"] == "credit"
                and j + 1 < len(rows)
                and rows[j + 1]["kind"] == "credit"
            ):
                witnesses.append((u, j, row["clock"]["credit"]))
            total -= 1
            peer = row["peer"]
            dst = 2 * int(peer[0]) + peer[1] if peer else N
            assert dst == N or (dst in SITES and u % 2 != dst % 2)
            assert edges.setdefault((u, row["contact"][1]), dst) == dst
        assert total == 1
    doors = [[edges[u, d] for d in range(3)] for u in SITES]
    incoming = [sorted(v for v in out if v != N) for out in doors]
    assert all(u in incoming[v] for u in SITES for v in incoming[u])
    assert len(witnesses) == 598
    return doors, incoming, witnesses


def settle(doors, incoming, state, source=None, burst=False):
    """Project service.c onto its books. The pages do not affect these fields."""
    stock, hand, mask = [a.copy() for a in state]
    if source is not None:
        stock[source] += 1
    books = [bytearray() for u in SITES]
    idle = lane = 0
    halves = 0
    while idle < 2:
        halves += 1
        assert halves <= 10000, "Replay exceeded the service bound"
        sent = {}
        for u in range(lane, N, 2):
            jobs = 2 if burst and stock[u] == 2 else min(3, max(0, stock[u] - 1))
            for _ in range(jobs):
                d = hand[u]
                books[u].append(8 * mask[u] + d)
                v = doors[u][d]
                assert (u, v) not in sent
                sent[u, v] = mask[u]
                stock[u] -= 1
                hand[u] = (d + 1) % 3
        for v in range(1 - lane, N, 2):
            for slot, u in enumerate(incoming[v]):
                if (u, v) in sent:
                    books[v].append(8 * sent[u, v] + 3 + slot)
                    mask[v] |= sent[u, v]
                    stock[v] += 1
        lane = 1 - lane
        idle = 0 if sent else idle + 1
    return (stock, hand, mask), books


def match(doors, incoming, words, journals, prior, source=None):
    """Check bilateral contacts including absolute door ordinals and local dates."""
    seen = prior[0].copy()
    outgoing = {}
    received = {}
    counts, dates, versions = [a.copy() for a in prior]
    for u, book in enumerate(words):
        for j, (op, row) in enumerate(zip(book, journals[u], strict=True)):
            d = op % 8
            assert row["owner"] == name(u) and row["packetLabels"] == op // 8
            assert row.get("grantsSincePrevious", []) == (
                [1] if j == 0 and source == u else []
            )
            assert row["version"] == versions[u] + 1 and row["previous"] == versions[u]
            versions[u] += 1
            if d < 3:
                counts[u, d] += 1
                assert row["kind"] == "debit"
                v = doors[u][d]
                assert row["peer"] == (name(v) if v != N else None)
                assert row["contact"] == [name(u), d, counts[u, d]]
                if v != N:
                    outgoing[u, d, counts[u, d]] = (v, op // 8)
            else:
                assert row["kind"] == "credit"
                dates[u] += 1
                v = incoming[u][d - 3]
                a, b, n = row["contact"]
                assert a == row["peer"] == name(v) and doors[v][b] == u
                seen[v, b] += 1
                assert seen[v, b] == n
                assert (v, b, n) not in received
                received[v, b, n] = (u, op // 8)
            assert (
                row["gateway"] == GATES[d if d < 3 else doors[u].index(v)]
                and row["clock"]["credit"] == dates[u]
            )
    assert outgoing == received
    return counts, dates, versions


def positions(words, source, doors, incoming):
    """Read a chain without stocks or an execution trace."""
    places = [source]
    pos = [0] * N
    while places[-1] != N:
        u = places[-1]
        d = words[u][pos[u]] % 8
        assert d < 3
        pos[u] += 1
        v = doors[u][d]
        if v != N:
            assert words[v][pos[v]] % 8 == 3 + incoming[v].index(u)
            pos[v] += 1
        places.append(v)
    assert pos == list(map(len, words))
    return places


def probe(panel, route, dates, hands, doors, incoming):
    """At each cut ask for a job before funding, then one more after one grant."""
    dates = dates.copy()
    hands = hands.copy()
    for k, (cut, current) in enumerate(zip(panel, route, strict=True)):
        if k:
            last = route[k - 1]
            hands[last] = (hands[last] + 1) % 3
            if current != N:
                dates[current] += 1
        assert len(cut) == N
        for u, (when, raw) in enumerate(cut):
            assert when == dates[u]
            expected = {}
            for i in range(1 + (u == current)):
                d = (hands[u] + i) % 3
                v = doors[u][d]
                expected.setdefault(str(u), bytearray()).append(248 + d)
                if v != N:
                    expected.setdefault(str(v), bytearray()).append(
                        251 + incoming[v].index(u)
                    )
            assert {x: p.hex() for x, p in expected.items()} == raw


def table(opening, witnesses):
    """Use only receipt, single issue, receipt triples at balance two."""
    response = {}
    work = 0
    for u, j, _ in witnesses:
        r = opening[u][j]
        d = r["contact"][1]
        assert r["packetLabels"] == 31
        other = r["peer"]
        work += other is not None
        v = N if other is None else 2 * int(other[0]) + other[1]
        assert response.setdefault((u, d), v) == v
    assert len(response) == 3 * N and work == 558
    assert sum(v != N for v in response.values()) == 108
    return response


def forecast(opening, response, source):
    """Predict the entire ordered itinerary before looking at the continuation."""
    hands = [
        (rows[0]["hand"] + sum(r["kind"] == "debit" for r in rows)) % 3
        for rows in opening
    ]
    route = [source]
    while route[-1] != N:
        assert len(route) <= 10000
        u = route[-1]
        route.append(response[u, hands[u]])
        hands[u] = (hands[u] + 1) % 3
    return route


def reject(words, source, doors, incoming):
    try:
        positions(words, source, doors, incoming)
    except (IndexError, AssertionError):
        return
    raise AssertionError("Accepted a non-single track")


def early_exits(doors, incoming, cold):
    """Repeat all interior triple deposits followed by a release at 0 or 37."""
    trials = read(
        "../exchanged_sources/mixed/batch/books.json.gz",
        "496b8a4668c31e2c647466f9f9fa1a737c5fd7c6a07cf0683ebf02befed58027",
    )["cold"]
    exits = []
    assert {int(u) for u, trial in trials.items() if "challenges" in trial} == set(
        range(20)
    )
    for u in range(20):
        trial = trials[str(u)]
        start = [a.copy() for a in cold]
        start[0][u] += 3
        settled, work = settle(doors, incoming, start)
        assert [x.hex() for x in work[32:]] == trial["outletBooks"][0]
        assert settled[0] == cold[0]
        for source in (0, 37):
            _, words = settle(doors, incoming, settled, source)
            assert [x.hex() for x in words] == trial["challenges"][str(source)][
                "allNewWords"
            ]
            route = positions(words, source, doors, incoming)
            if len(route) == 2:
                assert source == 37
                exits.append(u)
    assert 0 in exits and len(exits) == 7
    return exits


def audit():
    data = read(
        "arrival/books.json.gz",
        "fcc5b232301ad7cf4b86bbcc6f33ee2ad089d4d7f54be82483309b15abbd6ac7",
    )
    panels = read(
        "receipts.json.gz",
        "d29a6140024aa42fbe4552a5865fbfa56e332f45ed1e06003e5c49b2f6785610",
    )["flights"]
    opening = data["opening"]
    assert len(opening) == len(data["flights"]) == N
    doors, incoming, witnesses = local(opening)
    run_path(str(BASE / "opening.py"))["check"](opening, doors)
    response = table(opening, witnesses)
    predicted = [forecast(opening, response, u) for u in SITES]
    initial = tuple(
        [rows[0][k] for rows in opening] for k in ("stock", "hand", "labels")
    )
    cold, start = settle(doors, incoming, initial)
    prior = match(
        doors,
        incoming,
        start,
        [rows[1:] for rows in opening],
        (Counter(), [0] * N, [0] * N),
    )
    assert cold[0] == [1] * N and cold[2] == [31] * N
    assert sum(prior[1]) == 3132
    assert not any(settle(doors, incoming, cold)[1])
    lengths = []
    contrasts = []
    for source, (raw, rows, _) in enumerate(data["flights"]):
        final, words = settle(doors, incoming, cold, source)
        assert [bytes.fromhex(raw[str(u)]) for u in SITES] == words and final[
            0
        ] == cold[0]
        match(doors, incoming, words, rows, prior, source)
        route = positions(words, source, doors, incoming)
        assert route == predicted[source]
        lengths.append(len(route) - 1)
        broken = [b.copy() for b in words]
        del broken[route[1]][0]
        reject(broken, source, doors, incoming)
        extra = [a.copy() for a in cold]
        extra[0][source] += 1
        _, double = settle(doors, incoming, extra, source)
        reject(double, source, doors, incoming)
        if source < 2:
            panel = panels[source]
            assert panel["words"] == raw
            probe(panel["cuts"], route, prior[1], cold[1], doors, incoming)
        _, alt = settle(doors, incoming, cold, source, True)
        assert alt[source][:2] == bytes(
            [248 + cold[1][source], 248 + (cold[1][source] + 1) % 3]
        )
        assert double[source][:2] == alt[source][:2]
        reject(alt, source, doors, incoming)
        targets = [doors[source][x % 8] for x in alt[source][:2]]
        assert len(set(targets)) == 2
        for v in targets:
            if v != N:
                assert alt[v][0] == 251 + incoming[v].index(source)
        contrasts.append((N not in targets, sum(len(w) for w in alt)))
    assert min(lengths) == 13 and max(lengths) == 81
    assert sum(x for x, _ in contrasts) == 34
    assert len(panels) == 2 and lengths[:2] == [41, 60]
    assert sum(lengths) == 1879 and sum(len(f["cuts"]) for f in panels) == 103
    return dict(
        launches=N,
        immediate_from_37_after_triples=early_exits(doors, incoming, cold),
        lengths=lengths,
        issues=sum(lengths),
        arrivals=sum(lengths) - N,
        job_panels=103,
        stations_per_panel=N,
        split_receipts=sum(x for x, _ in contrasts),
        burst_entries=[n for _, n in contrasts],
        opening_examples=len(witnesses),
        opening_working_examples=558,
        measured_doors=len(response),
        predicted_paths_sha256=sha256(
            json.dumps(predicted, separators=(",", ":")).encode()
        ).hexdigest(),
        dropped_receipt_rejections=N,
        two_grant_rejections=N,
        burst_rejections=N,
        first_example=witnesses[0],
        represented_sites=len({u for u, j, t in witnesses}),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] not in ([], ["--check"]):
        raise SystemExit("Use --check to compare the saved reproduction.")
    raw = json.dumps(audit(), sort_keys=True, indent=2) + "\n"
    if sys.argv[1:]:
        assert raw.encode() == (BASE / "RECEIPT.json").read_bytes()
        print(
            "OW-04. 114 doors, 38 releases, 1879 issues, 3914 probe tests. All controls passed."
        )
    else:
        print(raw, end="")

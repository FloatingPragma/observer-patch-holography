"""Trace the two paid surpluses from their source grants to named collector debits."""

from collections import Counter, defaultdict, deque
from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXCHANGE = HERE.parents[3] / "experiments/particle_identification/photon/exchange"
A, B, MIXER = 1679, 1689, 1676
HASH = {
    "books.json.gz": "37ff6d012d64da7218e4bde84315163b012b286ba9618c7dd5ae0095399ca9e7",
    "held-books.json.gz": "e63125a1e3bedfb5e05dc6f6428ae3592057fc175b17ba8a94554bdc9db13000",
}


@dataclass(frozen=True)
class Event:
    kind: str
    site: int
    credit: int
    mask: int = 0
    peer: int = 0


def build(doors, shot, mode, solo_b):
    """Each node is a grant, a numbered notebook entry, or its named disposal."""
    books = {int(u): bytes.fromhex(v) for u, v in shot["books"].items()}
    sources = (A,) if mode == "A" else (B,) if mode == "B" else (A, B)
    cuts = {u: 0 for u in sources}
    delay = shot.get("delay")
    if delay is not None:
        cuts[A] = delay["secondSourceEntry"]
    events, capacity, causes = {}, Counter(), set()
    across, received = {}, {}
    cohabited, sinks = [], []
    for u, book in books.items():
        sequence = []
        near = doors[u]
        priorities = sorted(v for v in near if v // 2 % 257 != 139)
        credit = 0
        net = 0
        paid, got = Counter(), Counter()
        for i in range(len(book) + 1):
            if cuts.get(u) == i:
                sequence.append(((u, 0), Event("grant", u, credit)))
            if i == len(book):
                break
            v = book[i] & 7
            node = u, i + 1
            if v < 3:
                recipient = near[v]
                paid[recipient] += 1
                event = Event("issue", u, credit, book[i] >> 3, recipient)
                if recipient // 2 == 653:
                    assert u in (1301, 1311)
                    sink = -u, i + 1
                    events[sink] = Event("disposal", u, credit, event.mask, recipient)
                    capacity[node, sink] = 1
                    causes.add((node, sink))
                    sinks.append(sink)
                else:
                    across[u, recipient, paid[recipient]] = node
            else:
                sender = priorities[v - 3]
                credit += 1
                got[sender] += 1
                event = Event("receipt", u, credit, book[i] >> 3, sender)
                received[sender, u, got[sender]] = node
            sequence.append((node, event))
        last = None
        for node, event in sequence:
            if last is not None:
                # All consecutive records are causally ordered; only a
                # retained surplus can carry the funding across this edge.
                causes.add((last, node))
                if net:
                    capacity[last, node] = net
            last = node
            events[node] = event
            net += -1 if event.kind == "issue" else 1
            assert 0 <= net <= len(sources)
            if net == 2:
                cohabited.append(node)
        assert net == 0
    assert {u for u in cuts if (u, 0) in events} == set(sources)
    assert across.keys() == received.keys() and len(sinks) == len(sources)
    received_from = {}
    for edge, send in across.items():
        receipt = received[edge]
        assert events[send].mask == events[receipt].mask
        capacity[send, receipt] = 1
        causes.add((send, receipt))
        received_from[receipt] = send
    if mode == "same":
        causes.update([((A, 0), (B, 1)), ((B, 0), (A, 1))])
    elif mode == "apart":
        assert delay == {
            "secondSourceEntry": 0,
            "atJCredit": 1,
            "atJDebit": 0,
            "priorCollections": 0,
        }
        assert events[MIXER, 1].kind == "receipt" and events[MIXER, 1].peer == B
        causes.update([((MIXER, 1), (A, 0)), ((A, 0), (MIXER, 2))])
    elif mode == "clear":
        assert delay["priorCollections"] == 1
        first = {int(u): bytes.fromhex(seq) for u, seq in solo_b["books"].items()}
        assert cuts[A] == len(first.get(A, b""))
        cutbook = first.get(MIXER, b"")
        assert delay["atJCredit"] == sum((w & 7) >= 3 for w in cutbook)
        assert delay["atJDebit"] == sum((w & 7) < 3 for w in cutbook)
        for u, prefix in first.items():
            size = len(prefix)
            assert [w & 7 for w in books[u][:size]] == [w & 7 for w in prefix]
            if size:
                causes.add(((u, size), (A, 0)))
        for u, book in books.items():
            size = len(first.get(u, b""))
            if size < len(book):
                causes.add(((A, 0), (u, size + 1)))
    return (
        events,
        capacity,
        causes,
        received_from,
        sources,
        sorted(sinks, key=lambda n: (-n[0], n[1])),
        cohabited,
    )


def chronology(events, causes, reverse):
    """Two legal extensions, preserving every local entry, ticket and release cut."""
    need = Counter(v for _, v in causes)
    next_nodes = defaultdict(list)
    for u, v in causes:
        next_nodes[u].append(v)
    ready = {u for u in events if not need[u]}
    order = []
    while ready:
        u = (max if reverse else min)(ready)
        ready.remove(u)
        order.append(u)
        for v in next_nodes[u]:
            need[v] -= 1
            if not need[v]:
                ready.add(v)
    assert len(order) == len(events)
    return order


def path(start, end, capacity):
    near = defaultdict(list)
    for (u, v), count in capacity.items():
        if count:
            near[u].append(v)
    queue = deque([start])
    prior = {start: None}
    while queue and end not in prior:
        u = queue.popleft()
        for v in near[u]:
            if v not in prior:
                prior[v] = u
                queue.append(v)
    if end not in prior:
        return []
    edges = []
    while prior[end] is not None:
        edges.append((prior[end], end))
        end = prior[end]
    return edges[::-1]


def assignments(sources, sinks, capacity):
    out = set()
    for endpoint in sinks:
        first = path((sources[0], 0), endpoint, capacity)
        if not first:
            continue
        remaining = capacity.copy()
        remaining.subtract(first)
        used = (endpoint,)
        if len(sources) == 2:
            (other,) = set(sinks) - {endpoint}
            second = path((sources[1], 0), other, remaining)
            assert second
            remaining.subtract(second)
            used = endpoint, other
        assert not any(remaining.values()), (
            "Every held unit and every paid arc is accounted for"
        )
        out.add(used)
    return out


def enumerate_work(order, events, received_from, sources):
    """Independent token-by-token replay; fork both choices when a payer holds two."""
    states = {tuple(None for _ in sources)}
    for node in order:
        e = events[node]
        at = ("at", e.site)
        if e.kind == "disposal":
            continue
        future = set()
        for state in states:
            if e.kind == "grant":
                index = sources.index(e.site)
                assert state[index] is None
                change = [(index, at)]
            elif e.kind == "receipt":
                wire = ("wire", received_from[node])
                assert state.count(wire) == 1
                change = [(state.index(wire), at)]
            else:
                dest = (
                    ("sink", (-e.site, node[1]))
                    if e.peer // 2 == 653
                    else ("wire", node)
                )
                change = [(i, dest) for i, token in enumerate(state) if token == at]
                assert change
            for i, value in change:
                future.add(state[:i] + (value,) + state[i + 1 :])
        states = future
    assert all(all(p[0] == "sink" for p in state) for state in states)
    return {tuple(p[1] for p in state) for state in states}


def check():
    counts = Counter()
    selected = {}
    false_storage = 0
    witnesses = Counter()
    output_books = {}
    only_reporters = Counter()
    for name, fingerprint in HASH.items():
        blob = (EXCHANGE / name).read_bytes()
        assert hashlib.sha256(blob).hexdigest() == fingerprint
        data = json.loads(gzip.decompress(blob))
        doors = {int(u): v for u, v in data["doors"].items()}
        held = name.startswith("held")
        if not held:
            # Deliberately damage one received payload in the one-input control.
            single = deepcopy(data["shots"]["42/A/blank"])
            seq = bytearray.fromhex(single["books"][str(MIXER)])
            assert seq[0] & 7 >= 3
            seq[0] ^= 8
            single["books"][str(MIXER)] = seq.hex()
            try:
                build(doors, single, "A", None)
            except AssertionError:
                pass
            else:
                raise AssertionError("Unmatched receipt was accepted")
        for key, shot in data["shots"].items():
            opening, mode, *labels = key.split("/")
            b_key = f"{opening}/B" + ("" if held else "/blank")
            params = build(doors, shot, mode, data["shots"][b_key])
            events, capacity, causes, received_from, sources, sinks, cohabited = params
            choices = assignments(sources, sinks, capacity)
            orders = [chronology(events, causes, rev) for rev in (False, True)]
            assert all(
                enumerate_work(o, events, received_from, sources) == choices
                for o in orders
            )
            assert len(choices) in (1, 2)
            counts[mode, len(choices)] += 1
            if len(sources) == 1:
                continue
            # A reporting site can remember an earlier cause even after it
            # has spent the only available unit. Test that broader causal cone.
            loose = dict(capacity)
            for u, text in shot["books"].items():
                u = int(u)
                for i in range(1, len(text) // 2):
                    loose[(u, i), (u, i + 1)] = 1
            missed = any(
                path((s, 0), e, loose)
                and all(assignment[i] != e for assignment in choices)
                for i, s in enumerate(sources)
                for e in sinks
            )
            false_storage += int(missed)
            # Both units must first meet in a doubly funded local book to make
            # it possible to exchange their continuations.
            assert (len(choices) == 2) == bool(cohabited)
            meeting = min(cohabited, key=orders[0].index) if cohabited else None
            if meeting:
                assert meeting == min(cohabited, key=orders[1].index)
            readings = []
            for u in (MIXER, 1285):
                words = bytes.fromhex(shot["books"].get(str(u), ""))[:2]
                readings.append(len(words) == 2 and all((w & 7) >= 3 for w in words))
            witnesses[tuple(readings)] += 1
            assert any(readings) == (len(choices) == 2)
            if not held and labels == ["blank"]:
                pair = tuple(shot["books"].get(str(u), "") for u in (1301, 1311))
                assert output_books.setdefault(opening, pair) == pair
                only_reporters[opening, len(choices)] += 1
            if (
                not held
                and opening == "42"
                and mode == "clear"
                and labels == ["different"]
            ):
                assert [events[n].mask for n in sinks] == [2, 3]
                assert choices == {(sinks[1], sinks[0])}
            if not labels or labels == ["blank"]:
                result = {
                    "tickets": [[-n[0], n[1], events[n].credit] for n in sinks],
                    "sourceOrders": [
                        list(x)
                        for x in sorted(
                            tuple("AB"[ass.index(n)] for n in sinks) for ass in choices
                        )
                    ],
                    "firstMeeting": [meeting[0], events[meeting].credit]
                    if meeting
                    else None,
                }
                selected[("held" if held else "primary") + "/" + key] = result
    assert counts == {
        ("A", 1): 12,
        ("B", 1): 12,
        ("same", 2): 20,
        ("apart", 2): 5,
        ("apart", 1): 15,
        ("clear", 1): 20,
    }
    assert witnesses == {(True, False): 20, (False, True): 5, (False, False): 35}
    assert false_storage == 35
    # Three equally weighted time settings for each known primary opening.
    assert sum(max(only_reporters[w, k] for k in [1, 2]) for w in output_books) == 8
    # Two independently calibrated frequencies, equal unit work. Check the
    # equal-error point of the conditional two-source test in exact arithmetic.
    lo, hi = Fraction(4, 5), Fraction(6, 5)
    slope = 2 / (lo + hi)
    assert 1 - slope * lo == slope * hi - 1 == (hi - lo) / (hi + lo)
    return {
        "singles": 24,
        "simultaneousAmbiguous": 20,
        "afterMixerAmbiguous": 5,
        "afterMixerFixed": 15,
        "clearedFixed": 20,
        "falseLinksFromEmptyRegisters": false_storage,
        "bestOutputOnly": "8/12",
        "positiveWitness1676": 20,
        "positiveWitness1285": 5,
        "examples": selected,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the source attribution checks")
    print(json.dumps(check(), indent=2))

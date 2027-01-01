"""Exact timing witnesses on the eight settled books, independent of the native kernel."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHA = "7718a22313f812c5cf734ed06316723452afab1b2cc0bedc7e54655c83b726bc"
SITES = (8, 21, 38, 23, 10, 3, 19, 40)
RING = SITES[:6]
LEFT = dict(zip(RING, RING[-1:] + RING[:-1], strict=True))
RIGHT = {v: u for u, v in LEFT.items()}


def load():
    raw = decompress((HERE / "ring.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    data = json.loads(raw)
    assert tuple(data["sites"]) == SITES and len(data["books"]) == 4096
    assert len({tuple(t) for t in data["addresses"]}) == 8
    assert [a[1] for a in data["addresses"]] == [u % 2 for u in SITES]
    near = dict(zip(SITES, data["near"], strict=True))
    for u in SITES:
        assert all(v == 42 or u in near[v] for v in near[u])
    return data, near


def priority(data, mask):
    peers = {}
    for i, (u, base) in enumerate(zip(SITES, data["priority"], strict=True)):
        row = [v for v in base if v >= 0]
        assert row == sorted(v for v in data["near"][i] if v != 42)
        if u in RING and (row.index(LEFT[u]) > row.index(RIGHT[u])) != bool(
            mask >> i & 1
        ):
            j, k = row.index(LEFT[u]), row.index(RIGHT[u])
            row[j], row[k] = row[k], row[j]
        peers[u] = row
    return peers


def batches(near, peers, hands, books):
    # Charge each issue to its actual side and ordinal. A batch is only
    # a device to produce a witness. The exclusion uses local order alone.
    money = {u: 4 if u in RING else 0 for u in SITES}
    door = {
        u: near[u].index(RIGHT[u] if hands >> i & 1 else LEFT[u])
        for i, u in enumerate(RING)
    }
    door.update({19: 0, 40: 1})
    pos = Counter()
    ordinal = Counter()
    lane = 0
    quiet = 0
    while quiet < 2:
        sends = {}
        arrivals = {}
        contacts = {}
        for u in SITES:
            if u % 2 != lane:
                continue
            for _ in range(min(3, max(0, money[u] - 1))):
                d = door[u]
                assert books[u][pos[u]] == d
                pos[u] += 1
                money[u] -= 1
                door[u] = (d + 1) % 3
                ordinal[u, d] += 1
                v = near[u][d]
                event = (u, d, ordinal[u, d])
                sends.setdefault(u, []).append(event)
                if v != 42:
                    assert (u, v) not in contacts
                    contacts[u, v] = event
        for v in SITES:
            for k, u in enumerate(peers[v]):
                if (u, v) in contacts:
                    assert books[v][pos[v]] == 3 + k
                    pos[v] += 1
                    money[v] += 1
                    arrivals.setdefault(v, []).append(contacts.pop((u, v)))
        assert not contacts
        if sends:
            yield sends, arrivals
        quiet = 0 if sends else quiet + 1
        lane = 1 - lane
    assert all(pos[u] == len(books[u]) and money[u] <= 1 for u in SITES)


def signs(sends, arrivals, near):
    result = []
    for u in RING:
        if u in sends:
            seq = [near[u][d] for _, d, _ in sends[u]]
        else:
            seq = [v for v, _, _ in arrivals.get(u, [])]
        if not {LEFT[u], RIGHT[u]}.issubset(seq):
            return ()
        result.append(1 if seq.index(LEFT[u]) < seq.index(RIGHT[u]) else -1)
    return tuple(result)


def witness(sends, arrivals, bias):
    # Find integer issue dates. A common large positive base transfer
    # cancels within each receipt comparison. The bias is the same on
    # both directions of 21--38 and is held fixed through settlement.
    dates = {event: 0 for seq in sends.values() for event in seq}
    off = {
        event: bias if {event[0], v} == {21, 38} else 0
        for v, seq in arrivals.items()
        for event in seq
    }
    edges = [(a, b, 1) for seq in sends.values() for a, b in zip(seq, seq[1:])]
    edges.extend(
        (a, b, 1 + off[a] - off[b])
        for seq in arrivals.values()
        for a, b in zip(seq, seq[1:])
    )
    for _ in range(len(dates)):
        changed = False
        for a, b, w in edges:
            if dates[b] < dates[a] + w:
                dates[b] = dates[a] + w
                changed = True
        if not changed:
            break
    else:
        return False
    assert all(
        all(dates[a] < dates[b] for a, b in zip(seq, seq[1:])) for seq in sends.values()
    )
    assert all(0 <= t < 1000 for t in dates.values())
    for seq in arrivals.values():
        received = [dates[a] + 2000 + off[a] for a in seq]
        assert all(1000 < t < 4000 for t in received)
        assert all(a < b for a, b in zip(received, received[1:]))
    return True


def intake(sends, arrivals, peers):
    # One common flight and a fixed extra wait per incoming slot.
    issue = {e: t for seq in sends.values() for t, e in enumerate(seq)}
    for v, seq in arrivals.items():
        times = [issue[e] + 10 + 3 * peers[v].index(e[0]) for e in seq]
        assert all(2 < t < 20 for t in times)
        assert all(a < b for a, b in zip(times, times[1:]))


def paired(data, near):
    # Same six sites and outgoing hands. Change priorities only at
    # 21,23,3. The even senders' books stay identical through settlement.
    x, y = data["books"][1], data["books"][43]
    assert [u for u, a, b in zip(SITES, x, y, strict=True) if a != b] == [21, 23, 3]
    for mask, row, j, direction in [(1, x, 0, 1), (43, y, 4, -1)]:
        peers = priority(data, mask)
        books = dict(zip(SITES, map(bytes.fromhex, row), strict=True))
        turns = list(batches(near, peers, 0, books))
        sends, arrivals = turns[j]
        assert signs(sends, arrivals, near) == (direction,) * 6
        for v in RING[1::2]:
            assert [e[2] for e in arrivals[v]] == ([1, 1] if j == 0 else [3, 2])
        if j:
            for u in RING:
                assert (
                    sum(len(a.get(u, ())) + len(b.get(u, ())) for a, b in turns[:j])
                    == 9
                )
                assert len(sends.get(u, ())) + len(arrivals.get(u, ())) == 2


def check():
    data, near = load()
    paired(data, near)
    counts = Counter()
    rejected = set()
    for k, row in enumerate(data["books"]):
        hands, mask = divmod(k, 64)
        peers = priority(data, mask)
        books = dict(zip(SITES, map(bytes.fromhex, row), strict=True))
        turns = list(batches(near, peers, hands, books))
        a, b = (signs(*turn, near) for turn in turns[:2])
        w = tuple((a, b)[i % 2][i] for i in range(6))
        c = tuple((b, a)[i % 2][i] for i in range(6))
        assert sum(1 << i for i, v in enumerate(w) if v < 0) == hands
        assert sum(1 << i for i, v in enumerate(c) if v < 0) == mask
        if hands == 0 and mask in (0, 1):
            assert w == (1,) * 6 and c == (1 - 2 * mask, 1, 1, 1, 1, 1)
            assert [e[0] for e in turns[1][1][8]] == [[3, 21], [21, 3]][mask]
            assert [e[2] for e in turns[1][1][8]] == [1, 1]
        if hands == 42 and mask == 63:
            assert len(set(a)) == 2 and b == signs(*turns[4], near) == (-1,) * 6
        # A closed alternating comparison fixes a strict sign for the
        # alternating edge sum (even senders), or its negative (odd).
        required = set()
        for sends, arrivals in turns:
            intake(sends, arrivals, peers)
            s = signs(sends, arrivals, near)
            if len(set(s)) == 1:
                required.add(s[0] if 8 in sends else -s[0])
        # Necessity is by the sign identity, sufficiency by actual dates.
        # No failed numeric search gets counted as an exclusion.
        if len(required) == 2:
            rejected.add((hands, mask))
        else:
            bias = 64 * next(iter(required), 0)
            assert all(witness(*turn, bias) for turn in turns)
        counts[len(required)] += 1
    assert counts == {0: 3782, 1: 311, 2: 3}
    assert rejected == {(0, 0), (42, 63), (63, 63)}
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())

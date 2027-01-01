"""P forecasts two trips and H's bills using one middle date."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
BEAT = run_path(str(HERE.parent / "check.py"))
DIGEST = "7700bb59a0e5e168bd863a14a4095fabd29ccca5391042929ab4c61ba1981a87"
CUTS = range(169, 337)
P, H = 0, 1


def forecast(t, gap, order, a, b):
    """No side labels, extension, branch tapes or absolute credit from H."""
    assert (t, gap) in {(4, 5), (4, 6), (5, 5), (5, 7)}
    trips = {7: {}, 9: {}}

    def trip(station, launch, arrival, stamp):
        if arrival in CUTS:
            elapsed = arrival - launch + 1
            for word, peer in [(a, 2), (b, 4)]:
                elapsed += sum(
                    word[(j - 1) % 8]
                    for j in range(
                        launch, arrival + (order.index(peer) < order.index(H))
                    )
                )
            trips[station][arrival] = (stamp, launch, elapsed)

    for i in range(42):
        d = t + 8 * i
        trip(9, d - 2, d, 1 + 3 * i)
        c = t + 21 * i
        trip(7, c - 2, c, 1 + 9 * i)
        trip(7, c + 3, c + gap, 4 + 9 * i)
        trip(7, c + 11, c + 13, 7 + 9 * i)
    bills = []
    for j in CUTS:
        n = j - 1
        complete = 2 + 3 * n - j - (8 * n + 20) // 21 - (3 * n + 7) // 8
        c = int(gap == 7 and (j - t - 4) % 21 == 0)
        d = int(t == 5 and (j - t + 1) % 8 == 0)
        bills.append([complete + c + d, complete + d, complete + c, complete])
    return trips, bills


def enroll(door, order, book, middle):
    """Read P's ordinary word and delivered dates only, through intake ten."""
    groups = []
    credit = 0
    for end, x in enumerate(bytes.fromhex(book), 1):
        if x == door:
            groups.append(set())
        if x >= 3:
            peer = order[x - 3]
            assert peer not in groups[-1]
            groups[-1].add(peer)
            credit += 1
            if peer == H and len(groups) >= 9:
                a, b = (tuple(int(u in g) for g in groups[:8]) for u in (2, 4))
                t = 5 - b[2]
                if len(groups) == t + 5:
                    bit = middle[credit - 1]
                    assert bit in (1, 4)
                    return t, (5 if bit == 4 else t + 2), a, b, end, credit
    raise ValueError("P did not receive the required H issue")


def reports(row, marks, limit):
    """Return group -> (new mark, launch group, elapsed receipts at P)."""
    door = row["near"][P].index(row["ids"][H])
    slot = 3 + row["priority"][P].index(row["ids"][H])
    j = credit = last = 0
    sent, seen = {}, {}
    for x in bytes.fromhex(row["words"][P]):
        if x == door:
            j += 1
            if j > limit:
                break
            assert credit not in sent
            sent[credit] = j
        if x >= 3:
            credit += 1
            stamp = marks[P][credit - 1]
            if stamp != last:
                assert x == slot and j not in seen and stamp > last
                launch = marks[1][stamp - 1]
                seen[j] = stamp, sent[launch], credit - launch
                last = stamp
    return seen


def check_meter(stock, hand, send, take, tests, jobs):
    # Empty each enabled branch, comparing all bilateral pages. Then check
    # the full 342 turns at H, whose payees may receive but cannot refund.
    assert len(tests) == 4
    for extras, (pages, fresh) in zip([(), (10,), (9,), (9, 10)], tests, strict=True):
        live = (6, 7, 8) + extras
        paid = defaultdict(bytearray)
        s, d = stock.copy(), hand.copy()
        while any(s[u] > 1 for u in live):
            for u in live:
                if s[u] <= 1:
                    continue
                v = send[u][d[u]]
                paid[u].append(d[u])
                d[u] = (d[u] + 1) % 3
                s[u] -= 1
                s[v] += 1
                if v != 11:
                    paid[v].append(3 + take[v].index(u))
        assert {str(k): v.hex() for k, v in paid.items()} == pages
        assert 0 < fresh < 1026 and s[H] - 1 + fresh == 1026
        word = {str(H): (bytes((d[H] + k) % 3 for k in range(3)) * 342).hex()}
        for v in send[H]:
            word[str(v)] = (bytes([3 + take[v].index(H)]) * 342).hex()
        assert word == jobs


def audit(row, data):
    """Replay ordinary service and marks for all three possible registrations."""
    ids = row["ids"] + [row["sink"]]
    send = [[ids.index(v) for v in doors] for doors in row["near"]]
    take = [[ids.index(v) for v in peers if v >= 0] for peers in row["priority"]]
    stock, hand = row["stock"] + [0], row["hand"][:]
    tape = [bytearray() for _ in send]
    targets = (P, H, 7, 9)
    # Passive registers propagate independently. Verify the separate
    # native runs here by tracking their maxima together.
    known = [[0] * 4 for _ in send]
    history = {u: [] for u in targets}
    j = step = 0
    while stock[-1] < 2048:
        paid = set()
        for u in range(11):
            if ids[u] % 2 != step % 2:
                continue
            for _ in range(min(3, stock[u] - 1)):
                v = send[u][hand[u]]
                tape[u].append(hand[u])
                hand[u] = (hand[u] + 1) % 3
                paid.add((u, v))
                stock[u] -= 1
                stock[v] += 1
        for v in range(11):
            for slot, u in enumerate(take[v]):
                if (u, v) in paid:
                    tape[v].append(3 + slot)
                    known[v] = list(map(max, known[v], known[u]))
                    if v in targets:
                        known[v][targets.index(v)] = len(history[v]) + 1
                        history[v].append(known[v])
        if (P, H) in paid:
            j += 1
            if j in CUTS:
                assert len(tape[H]) - len(history[H]) == 3 * (j - 1)
                check_meter(
                    stock, hand, send, take, data["tests"][j - 169], data["jobs"]
                )
        step += 1
        assert step < 5000
    assert j >= 336 and stock == [1] * 11 + [2048]
    assert row["words"] == [w.hex() for w in tape]
    for i, u in enumerate(targets[1:], 1):
        pair = row["front"] if u == H else data[str(u)]
        assert pair == [[x[i] for x in history[P]], [y[P] for y in history[u]]]


def verify():
    raw = decompress((HERE.parent / "free.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == BEAT["HASH"]
    labs = json.loads(raw)
    raw = decompress((HERE / "terminal.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    records = json.loads(raw)
    assert len(labs) == 16
    clocks, alternatives = Counter(), defaultdict(list)
    prefixes = defaultdict(list)
    for lab, data in zip(labs, records, strict=True):
        order = [lab["ids"].index(v) for v in lab["priority"][P]]
        door = lab["near"][P].index(lab["ids"][H])
        t, gap, a, b, end, num = enroll(door, order, lab["words"][P], data["7"][P])
        key = (lab["level"], lab["reverse_priority"], t)
        prefixes[key].append(
            (lab["words"][P][: 2 * end], data["7"][P][: num - 1], data["7"][P][num - 1])
        )
        trips, bills = forecast(t, gap, order, a, b)
        q = t + gap
        first = reports(lab, data["7"], 12)
        assert list(first) == [t, q] and first[q][0] == 4
        for target, want in trips.items():
            actual = reports(lab, data[str(target)], 336)
            assert {j: actual[j] for j in actual if j in CUTS} == want
            clocks.update((target, x[2]) for x in want.values())
        assert bills == [[r[1] for r in tests] for tests in data["tests"]]
        c = [w[0] - w[1] for w in bills]
        d = [w[0] - w[2] for w in bills]
        assert (sum(c), sum(d)) == (8 * (q - t == 7), 21 * (t == 5))
        assert sum(x * y for x, y in zip(c, d)) == (q - t == 7)
        audit(lab, data)
        if t == 5:
            alternatives[lab["level"], lab["reverse_priority"]].append(
                (lab["words"][:2], lab["front"], data["9"], t, q, bills)
            )
    assert len(prefixes) == 8
    for left, right in prefixes.values():
        assert left[:2] == right[:2] and (left[2], right[2]) == (4, 1)
    assert len(alternatives) == 4
    for left, right in alternatives.values():
        assert left[:4] == right[:4] and (left[4], right[4]) == (10, 12)
        assert [b[-1] for b in left[5]] == [b[-1] for b in right[5]]
        assert sum(x != y for x, y in zip(left[5], right[5], strict=True)) == 8
    assert clocks.total() == 720
    print("Round trips by station and P receipts", sorted(clocks.items()))
    print("Verified", 16 * len(CUTS) * 4, "bills and four matched pairs.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions.")
    verify()

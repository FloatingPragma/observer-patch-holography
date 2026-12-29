"""Decode the two-source scan at observer 5, then audit both sources and sham trials."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "read.py"))
load, unpack, read_books = (T[k] for k in ("load_books", "unpack", "read_books"))
A, B, CLOCK, R = 0, 8, 16, 5


def slots(word, incoming):
    """Receipts and payer identities at R are the only input to the pickup."""
    mark, hit = -1, {}
    for x in word:
        assert 3 <= x % 8 < 6
        payer = incoming[x % 8 - 3]
        if payer == CLOCK:
            mark += 1
        else:
            assert payer in (A, B) and payer not in hit and 0 <= mark < 3
            hit[payer] = mark
    assert mark == 3
    return hit


def delta(unit, u, peers, before, after):
    step = [unit[u] - unit[v] for v in peers]
    assert sum(step) % 3 == 0
    return (sum(step[:after]) - sum(step[:before])) % 3


def check_probes(snapshot, roster, hands, stocks):
    assert set(map(int, snapshot)) == {A, B, R}
    for su, row in snapshot.items():
        u = int(su)
        for grant, key in ((1, "price"), (0, "free")):
            bits = unpack(row[key])
            _, amounts, exits, _, n = read_books(
                bits, roster, hands, stocks, {u: grant}
            )
            expected = 1 if grant else stocks[u] - 1
            assert n == expected and len(bits.get(u, b"")) == n
            assert not any(exits.values()) and amounts[u] == stocks[u] + grant - n
            if n:
                assert bits[u][0] % 8 == hands[u]


def audit():
    survey = load(HERE.parents[1] / "receipts.json.gz")
    books = load(HERE / "receipts.json.gz")
    unit, _ = T["calibrations"]()
    counts = Counter()
    reference = {}
    assert set(map(int, books)) == {19, 16, 15}
    raw = books["19"]["0/0/forward"]["science"][str(R)]
    oracle = slots(bytes.fromhex(raw), survey["19"]["roster"][str(R)][1])
    offset = (oracle[A] - oracle[B]) % 3
    expected = {
        f"{a}/{b}/{s}"
        for a, b, s in product(range(4), range(4), ("forward", "reverse"))
    }
    expected.update(f"1/1/{s}" for s in ("burst0", "burst2", "shutA", "shutB"))
    for m, mount in books.items():
        roster = {int(k): v for k, v in survey[m]["roster"].items()}
        archive = unpack(survey[m]["cold"])
        initial, ones, _, _, _ = read_books(
            archive, roster, dict.fromkeys(roster, None), dict.fromkeys(roster, 4), {}
        )
        assert set(ones.values()) == {1} and set(roster[R][0]) == {A, B, CLOCK}
        assert set(mount) == expected
        scans = {}
        for name, row in mount.items():
            a, b, mode = name.split("/")
            k_a, k_b = int(a), int(b)
            science = unpack(row["science"])
            seen = slots(science[R], roster[R][1])
            reading = (seen[A] - seen[B] - offset) % 3 if len(seen) == 2 else None
            hands, stocks = initial, ones
            funded = Counter()
            setup_at_R = b""
            for u, k, (funds, raw) in zip(
                (A, B), (k_a, k_b), row["setup"], strict=True
            ):
                side = initial[u]
                near = roster[u][0]
                assert funds == [
                    u if step < k else near[(side + step) % 3] for step in range(3)
                ]
                bits = unpack(raw)
                assert sum(x % 8 < 3 for x in bits.get(u, b"")) == k
                hands, stocks, e, _, paid = read_books(
                    bits, roster, hands, stocks, Counter(funds)
                )
                assert not any(e.values()) and paid == k
                setup_at_R += bits.get(R, b"")
                funded.update(funds)
            assert funded.total() == 6
            match = {
                v: 1 + int(v in roster[A][0]) + int(v in roster[B][0]) for v in roster
            }
            assert stocks == match
            assert all(hands[u] == initial[u] for u in roster if u not in (A, B))
            due = (
                delta(unit, A, roster[A][0], initial[A], hands[A])
                + delta(unit, B, roster[B][0], initial[B], hands[B])
            ) % 3
            assert due == (k_b - k_a) % 3
            check_probes(row["prepared"], roster, hands, stocks)
            first, cut, last = row["receiverCredits"]
            assert first == T["credits"](archive[R]) and cut == first + len(setup_at_R)
            assert last == cut + len(science[R])
            receiver_words = setup_at_R + science[R]
            journal = row["receiverJournal"]
            assert [t["clock"]["credit"] for t in journal] == list(
                range(first + 1, last + 1)
            )
            assert [t["version"] for t in journal] == list(
                range(len(archive[R]) + 1, len(archive[R]) + 1 + len(receiver_words))
            )
            assert len(receiver_words) == len(journal)
            for x, entry in zip(receiver_words, journal, strict=True):
                assert entry["kind"] == "credit" and entry["packetLabels"] == x // 8
                payer = roster[R][1][x % 8 - 3]
                assert entry["peer"][1] == payer % 2
            grants = {A: 3, B: 3, CLOCK: 12}
            final, after, exits, _, tot = read_books(
                science, roster, hands, stocks, grants
            )
            assert not any(exits.values())
            live = {A, B} - {
                u for u, tag in ((A, "shutA"), (B, "shutB")) if mode == tag
            }
            assert set(seen) == live and tot == 12 + 3 * len(live)
            for u in (A, B, CLOCK):
                assert sum(x % 8 < 3 for x in science.get(u, b"")) == (
                    12 if u == CLOCK else 3 * int(u in live)
                )
            assert final == hands
            check_probes(row["readout"], roster, final, after)
            assert stocks[R] == 3 and after[R] == 3 + 4 + len(live)
            assert unit[A] == 1 and unit[B] == 0 and unit[R] == 2
            scans[name] = (reading, due, seen, journal, after)
            if mode in ("forward", "reverse"):
                assert reading == due
                counts["measured"] += 1
            elif mode.startswith("shut"):
                assert reading is None
                counts["shutter"] += 1
        normal = scans["0/0/forward"][4]
        assert all(
            result[4] == normal for key, result in scans.items() if "shut" not in key
        )
        for genuine, sham in (
            ("0/1/forward", "1/1/burst2"),
            ("2/1/forward", "1/1/burst0"),
        ):
            x, y = scans[genuine], scans[sham]
            assert x[0] == y[0] == x[1] and y[1] == 0 and x[1] != 0
            assert x[2:] == y[2:]
            assert mount[genuine]["readout"][str(R)] == mount[sham]["readout"][str(R)]
            assert mount[genuine]["science"][str(R)] == mount[sham]["science"][str(R)]
            counts["matching_shams"] += 1
        for a, b in ((0, 0), (0, 1), (1, 1), (2, 1)):
            x = scans[f"{a}/{b}/forward"]
            entry = (x[2][A], x[2][B], x[0])
            assert reference.setdefault((a, b), entry) == entry
    assert counts == {"measured": 96, "shutter": 6, "matching_shams": 6}
    return dict(counts), reference


def replay_frame():
    counts, readings = audit()

    def sample(k):
        a, b, r = readings[k]
        return f"{a}/{b} → " + ("0", "+1", "−1")[r]

    return {
        "label": "Read two compensated turns from one neighbour’s notebook",
        "evidence": "event_balance/portable_charge/ternary/pickup/README.md",
        "substrate": "Workers 0 and 8 turn their ready doors at matched holdings. Their common neighbour 5 receives clock marks from 16 and one payment from each source.",
        "observer": "5 compares which of three locally marked intervals contains each payer. Parking either source leaves the difference unreadable.",
        "clock": "Four ordinary payments by 16 delimit three slots in 5’s own notebook. Source order is reversed on matched copies.",
        "reading": "With one funded issue per source per interval, the relative slots predict the localized residue. A zero-residue preparation duplicates the complete receiver journal by changing when one emitter may pay.",
        "values": [
            {"label": "Ordinary scans decoded", "value": str(counts["measured"])},
            {
                "label": "Slots at 0 / 8, then the two signed readings",
                "value": sample((0, 1)) + " and " + sample((2, 1)),
            },
            {
                "label": "Zero-residue shams matching a signed receiver journal",
                "value": str(counts["matching_shams"]),
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())

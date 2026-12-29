"""Read calibrated rotor thresholds from both ends and observer 16's closed book."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHECK = runpy.run_path(
    str(HERE.parents[1] / "charge_profile/shared_reference/read.py")
)["check_books"]
SOURCE, FIRST, SECOND, RECEIVER, PILOT = 25, 8, 5, 16, 19


def words(books, station):
    return bytes.fromhex(books.get(str(station), ""))


def local_gate(books, station, door_order, priority, stock, expected_senders):
    """Every outgoing ticket is affordable when issued, on its calibrated door."""
    paid = 0
    for mark in words(books, station):
        if mark < 3:
            assert stock >= 2 and mark == door_order[paid % 3]
            paid += 1
            stock -= 1
        else:
            assert priority[station][mark - 3] in expected_senders
            stock += 1
    return stock, paid


def detector(books, priority):
    """The late binary reader can ignore how many 5 receipts lay between 19's marks."""
    local = [mark for frame in books for mark in words(frame, RECEIVER)]
    assert all(3 <= mark < 6 for mark in local)
    senders = [priority[RECEIVER][mark - 3] for mark in local]
    assert len(senders) >= 2 and senders[0] == senders[-1] == PILOT
    assert all(u == SECOND for u in senders[1:-1])
    return len(senders) - 2


def forwards(n, first):
    return (n + 3 - first) // 3


def read_panel(panel):
    doors, priority = panel["doors"], panel["priority"]
    assert [doors[u] for u in (SOURCE, FIRST, SECOND, PILOT)] == [
        [26, 32, 8],
        [5, 25, 7],
        [0, 16, 8],
        [10, 30, 16],
    ]

    def ledger(frame):
        return CHECK(frame, doors, priority)

    def turn(frame, station, n):
        assert ledger(frame) == Counter({(station, v): n for v in doors[station]})

    settings = {}
    for key, u, destination in (("first", FIRST, SECOND), ("second", SECOND, RECEIVER)):
        for h in (1, 2, 3):
            frame = panel["calibration"][key][str(h)]
            turn(frame, u, 1)
            seq = list(words(frame, u))
            assert len(seq) == 3 and seq == [(seq[0] + j) % 3 for j in range(3)]
            assert doors[u][seq[h - 1]] == destination
            settings[u, h] = seq
    staged, coupled = {}, {}
    for row in panel["shots"]:
        a, b, n = row["a"], row["b"], row["n"]
        p, r = row["resident"]
        turnover1, turnover2 = settings[FIRST, a], settings[SECOND, b]
        turn(row["prep"], SOURCE, n)
        turn(row["open"], PILOT, 1)
        turn(row["close"], PILOT, 1)
        assert (
            words(row["prep"], FIRST) == bytes([3 + priority[FIRST].index(SOURCE)]) * n
        )
        assert not words(row["prep"], SECOND)
        incoming = ledger(row["first"])
        outgoing = ledger(row["second"])
        assert all(u == FIRST for u, v in incoming) and all(
            u == SECOND for u, v in outgoing
        )
        balance1, sent1 = local_gate(
            row["first"], FIRST, turnover1, priority, p + n, set()
        )
        balance2, sent2 = local_gate(
            row["second"],
            SECOND,
            turnover2,
            priority,
            r + incoming[FIRST, SECOND],
            set(),
        )
        assert balance1 <= 1 and balance2 <= 1
        assert sent1 == max(0, p + n - 1)
        assert incoming[FIRST, SECOND] == forwards(sent1, a)
        assert sent2 == max(0, r + forwards(sent1, a) - 1)
        received = detector(
            (row["open"], row["first"], row["second"], row["close"]), priority
        )
        assert received == outgoing[SECOND, RECEIVER] == forwards(sent2, b)
        assert (received > 0) == (n >= a + 3 * (b - 1) + (1 - p) + 3 * (1 - r))
        assert (a, b, p, r, n) not in staged
        staged[a, b, p, r, n] = received
        if (p, r) != (1, 1):
            assert "feedback" not in row
            continue

        # Each of the j earlier downstream payments can refund at most one.
        # The prefix test excludes a spurious solution funded by future refunds.
        refund_pos = next(
            i + 1 for i, k in enumerate(turnover2) if doors[SECOND][k] == FIRST
        )

        def refunded(j):
            return forwards(j, refund_pos)

        possible = 0
        while possible + 1 <= forwards(n + refunded(possible), a):
            possible += 1
            # Reaching j needs a+3(j-1) upstream grants, with at most j-1
            # refunded beforehand. This bound doesn't impose a source cap.
            assert a + 2 * (possible - 1) <= n
        expected = forwards(possible, b)
        early = refunded(b - 1)
        assert early == int(b == 3)
        assert (expected > 0) == (n >= a + 3 * (b - 1) - early)
        assert set(row["feedback"]) == {"firstThenSecond", "secondThenFirst"}
        for branch in row["feedback"].values():
            service = branch["service"]
            turn(branch["close"], PILOT, 1)
            motion = ledger(service)
            assert all(u in (FIRST, SECOND) for u, v in motion)
            balance1, sent1 = local_gate(
                service, FIRST, turnover1, priority, n + 1, {SECOND}
            )
            balance2, sent2 = local_gate(
                service, SECOND, turnover2, priority, 1, {FIRST}
            )
            assert balance1 == balance2 == 1
            assert sent2 == possible and motion[SECOND, FIRST] == refunded(possible)
            assert sent1 == n + motion[SECOND, FIRST] and motion[FIRST, SECOND] == sent2
            observed = detector((row["open"], service, branch["close"]), priority)
            assert observed == motion[SECOND, RECEIVER] == expected
        assert (a, b, n) not in coupled
        coupled[a, b, n] = expected
    assert set(staged) == set(
        product(range(1, 4), range(1, 4), range(2), range(2), range(11))
    )
    assert set(coupled) == set(product(range(1, 4), range(1, 4), range(11)))
    return dict(staged=staged, coupled=coupled)


def verified():
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        data = json.load(stream)
    assert data["version"] == 1 and data["sites"] == dict(
        source=SOURCE, first=FIRST, second=SECOND, receiver=RECEIVER, pilot=PILOT
    )
    assert [panel["reverse"] for panel in data["panels"]] == [False, True]
    normal, reversed_panel = data["panels"]
    assert all(
        normal["priority"][u] == list(reversed(reversed_panel["priority"][u]))
        for u in (FIRST, SECOND, RECEIVER)
    )
    normal = read_panel(normal)
    assert normal == read_panel(reversed_panel)
    return normal


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    maps = verified()
    changed = [
        (a, b, n)
        for (a, b, n), v in maps["coupled"].items()
        if bool(v) != bool(maps["staged"][a, b, 1, 1, n])
    ]
    assert sorted(changed) == [(1, 3, 6), (2, 3, 7), (3, 3, 8)]
    print(
        "Verified 792 staged releases and 396 coupled releases. Feedback first changes the binary report at",
        sorted(changed),
    )

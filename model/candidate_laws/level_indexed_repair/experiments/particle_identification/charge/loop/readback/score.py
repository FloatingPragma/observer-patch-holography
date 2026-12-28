"""Replay bilateral records, decode a single receipt, and test transfer to new sites."""

from collections import Counter, deque
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "return"))
from returns import packet, GRID, verify, calibrate, read_meter  # noqa: E402

X, Y, D, J = 32670726, 32670751, 32670746, 32674310
MAIN = GRID[2]
ROUTES = ((X, 32670723, 32670744, Y, D), (X, 32670725, 32670748, Y, D))
REPORT = {32674305: 0, 32674309: 1, 32674307: 2}
CONTROL = (33360908, 33360911, 33360904)
GATE = 32674326
BRANCH = 32674323


def tape(stage, u):
    return bytes.fromhex(stage["books"].get(str(u), ""))


def single(stage, roster, before):
    """The single added unit either rests immediately or starts one chain."""
    if not stage["grants"]:
        assert not stage["books"]
        return []
    (u,) = stage["grants"]
    remaining = {int(k): deque(bytes.fromhex(v)) for k, v in stage["books"].items()}
    path = [u]
    while before[u]:
        assert before[u] == 1
        word = remaining[u].popleft()
        assert word % 8 < 3
        v = roster[str(u)][0][word % 8]
        path.append(v)
        assert v // 2 % 257 != 139
        receipt = remaining[v].popleft()
        assert receipt % 8 >= 3 and word // 8 == receipt // 8
        assert roster[str(v)][1][receipt % 8 - 3] == u
        u = v
    assert not any(remaining.values())
    return path


def payer(stage, roster, u):
    (word,) = (w for w in tape(stage, u) if w % 8 >= 3)
    assert 3 <= word % 8 < 6
    return roster[str(u)][1][word % 8 - 3], word // 8


def collision(shots, roster):
    """What is identical even after a comparison of local prefixes?"""
    pos, zero, neg = (shots[str(u)] for u in CONTROL)
    assert pos["query"] == zero["query"] == neg["query"]
    active = set(map(int, zero["query"]["books"]))
    assert 33360908 in active and not active.intersection({33360911, 33360904})
    for a, b, sites in ((zero, neg, set()), (zero, pos, {33360908})):
        assert {
            u for u in active if tape(a["flight"], u) != tape(b["flight"], u)
        } == sites
        assert all(
            u not in active
            for u in a["flight"]["grants"] + b["flight"]["grants"]
            if u not in sites
        )
    # One extra earlier receipt at the common payer is a positive control.
    v = 33360908
    (first,) = tape(pos["flight"], v)
    receipt, second = tape(zero["flight"], v)
    assert first == second < 3 and roster[str(v)][1][receipt - 3] == 33360911


def side_information(data):
    """Count identical records across arms for all six differently labelled pairs."""
    for priority, far in product(range(2), repeat=2):
        for labels, bypass, marks, expected in (
            (MAIN, 0, 0, (0, 6, 0)),
            (MAIN, 1, 0, (0, 6, 6)),
            (CONTROL, 0, 0, (0, 6, 6)),
            (MAIN, 0, 1, (0, 0, 0)),
        ):

            def observed(arm, u):
                case = data["shots"][f"{priority}/{arm}/{far}/{bypass}/{marks}"][str(u)]
                return (
                    tape(case["flight"], Y),
                    tape(case["flight"], D),
                    tape(case["query"], J),
                )

            matches = [
                tuple(a == b for a, b in zip(observed(0, i), observed(1, j)))
                for i in labels
                for j in labels
                if i != j
            ]
            assert tuple(map(sum, zip(*matches))) == expected
            if labels == MAIN and not bypass and not marks:
                assert all(observed(0, i)[2] == observed(1, i)[2] for i in labels)


def check():
    data = packet(HERE / "books.json.gz")
    original = packet(HERE.parent / "books.json.gz")
    for key in ("sites", "support", "paths", "outlets"):
        assert data[key] == original[key]
    q, offsets = calibrate(data)
    assert (q, offsets) == calibrate(original)
    assert [q.get(u, 0) for u in MAIN] == [0, 1, 2]
    assert [q.get(u, 0) for u in CONTROL] == [1, 0, 2]
    assert {D, J}.isdisjoint(set(data["parked"]) | set(offsets))
    assert set(offsets) <= set(data["parked"])
    counts = Counter()
    ports = {}
    transfers = {}
    standards = {}
    paths = {}
    first_words = {}
    settings = list(product(range(2), repeat=5))
    assert len(data["shots"]) == len(settings)
    side_information(data)
    for rev, arm, long, bypass, marks in settings:
        key = f"{rev}/{arm}/{long}/{bypass}/{marks}"
        cases = data["shots"][key]
        roster = data["rosters"][rev]
        for u, (doors, incoming) in roster.items():
            assert incoming == sorted(
                (v for v in doors if v // 2 % 257 != 139), reverse=bool(rev)
            )
            if u in original["rosters"][rev]:
                assert [doors, incoming] == original["rosters"][rev][u]
        assert len(cases) == (5 if marks else 21)
        assert {str(i) for i in (*MAIN, D)} | {"blank"} <= cases.keys()
        blank = read_meter(cases["blank"]["probe"], offsets)
        cross = Counter()
        sources = set()
        menu = {}
        for k, trial in cases.items():
            u = None if k == "blank" else int(k)
            flight, query, probe = (trial[j] for j in ("flight", "query", "probe"))
            assert flight["grants"] == ([] if u is None else [u])
            assert query["grants"] == [D] and probe["grants"] == sorted(offsets)
            balance = Counter(data["parked"])
            last = {}
            out = single(flight, roster, balance)
            _, loss = verify(flight, roster, balance, last)
            assert not loss and balance[D] == int(u is not None) and not balance[J]
            back = single(query, roster, balance)
            _, loss = verify(query, roster, balance, last)
            assert not loss and all(balance[v] == 1 for v in offsets)
            verify(probe, roster, balance, last)
            measured = (read_meter(probe, offsets) - blank) % 3
            assert measured == q.get(u, 0)
            counts["trials"] += 1
            if u is None:
                assert back == [D] and not query["books"]
                continue
            assert out[-1] == D and back[0] == D and GATE in back
            if u == D:
                assert out == [D]
                standards[key] = [len(back) - 1, back[-1]]
                assert back[-1] == (32676868 if long and not bypass else J)
                continue
            assert out[out.index(X) :] == list(ROUTES[arm])
            assert out[out.index(X) - 1] == 32670721 and not tape(flight, J)
            sources.update(out[: out.index(X)])
            a = 8 << arm if marks else 0
            mask = a | (1 << MAIN.index(u)) if marks else 0
            assert payer(flight, roster, Y) == (ROUTES[arm][-3], mask)
            assert payer(flight, roster, D) == (Y, mask)
            assert back[-1] == J and back.count(J) == 1 and back.count(D) == 1
            assert not {X, Y}.intersection(back)
            assert back[16 + 6 * long] == GATE
            assert back[17 + 6 * long] == (32674325 if bypass else BRANCH)
            assert (BRANCH in back) == (not bypass)
            sender, received = payer(query, roster, J)
            assert sender == back[-2] and sender in REPORT
            assert received == mask | (
                2 if marks and not bypass and u == MAIN[2] else 0
            )
            answer = REPORT[sender]
            if not marks:
                assert all(
                    w < 6
                    for stage in (flight, query)
                    for raw in stage["books"].values()
                    for w in bytes.fromhex(raw)
                )
                assert all(
                    tape(flight, D) + tape(query, D)
                    == tape(cases[str(v)]["flight"], D)
                    + tape(cases[str(v)]["query"], D)
                    for v in MAIN
                )
                assert (
                    query
                    == data["shots"][f"{rev}/{1 - arm}/{long}/{bypass}/0"][k]["query"]
                )
                cross[answer, measured] += 1
                counts["unmarked"] += 1
            if bypass:
                assert answer == 2
                assert back[16 + 6 * long :] == [
                    GATE,
                    32674325,
                    32674330,
                    32674335,
                    32674328,
                    32674307,
                    J,
                ]
            if u in MAIN:
                assert out.index(X) == 10
                if not bypass:
                    assert answer == measured
                    assert len(back) - 1 == (26, 20, 28)[answer] + 6 * long
                    counts["enrolled_marked" if marks else "enrolled"] += 1
                    menu[k] = [sender, len(back) - 1]
                    if not (rev or long or marks or arm):
                        paths[k] = back
            if not (marks or long or bypass):
                first_words[key, k] = (tape(flight, D), tape(query, J))
        if not marks:
            assert {str(u) for u in sources} | {str(D), "blank"} == cases.keys()
            if not bypass:
                collision(cases, roster)
                assert cross == Counter(
                    {(i, j): 1 for i, j in product(range(3), repeat=2)}
                ) + Counter({(0, 0): 8, (2, 0): 2})
                counts["held"] += 16
                counts["held_correct"] += sum(cross[i, i] for i in range(3)) - 3
                transfers[key] = [[cross[i, j] for j in range(3)] for i in range(3)]
        if menu:
            ports[key] = menu
    # A priority reversal permutes receipt slot numbers. Compare each setting
    # separately here. Both physical payers were already checked above.
    for priority in ("0", "1"):
        pairs = {
            pair for (key, _), pair in first_words.items() if key.startswith(priority)
        }
        assert len({a for a, b in pairs}) == 1
        assert len({b for a, b in pairs}) == 3
    assert counts == dict(
        trials=416,
        unmarked=304,
        enrolled=24,
        enrolled_marked=24,
        held=128,
        held_correct=64,
    )
    return dict(
        counts=counts,
        receipts_and_steps=ports,
        confusion=transfers,
        direct_controls=standards,
        short_returns=paths,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    result = check()
    path = HERE / "readings.json"
    if "--record" in sys.argv:
        with path.open("x") as out:
            out.write(json.dumps(result, indent=2, sort_keys=True) + "\n")
    assert result == json.loads(path.read_text())
    print(result["counts"])

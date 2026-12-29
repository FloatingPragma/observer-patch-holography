"""Read each payment on each side and compare command-order records."""

from collections import Counter, defaultdict
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
D = runpy.run_path(str(HERE / "design.py"))
ARMS = ("AB", "BA", "B", "AAB", "AAAB")


def words(raw):
    return {int(u): bytes.fromhex(t) for u, t in raw.items()}


def run(funds, working, roster, stock, hand):
    books = defaultdict(bytearray)
    for site in funds:
        u = site
        stock[u] += 1
        while u in working and stock[u] > 1:
            door = hand[u]
            v = roster[u][0][door]
            books[u].append(door)
            books[v].append(3 + roster[v][1].index(u))
            hand[u] = (door + 1) % 3
            stock[u] -= 1
            stock[v] += 1
            u = v
    return {u: bytes(t) for u, t in books.items()}


def verify_job(result, target, roster, stock, hand):
    price, records = result
    assert price == 2 - stock[target] and price in (1, 2)
    assert words(records) == run(
        [target] * price, {target}, roster, stock.copy(), hand.copy()
    )


def check():
    base, cases = D["panel"]()
    records = D["load"](HERE / "books.json.gz")
    archive = D["load"](D["SOLO"] / "books.json.gz")
    ring = base["ring"]
    src = ring[2]
    witness = None
    expected = None
    for pr, group in enumerate(records):
        roster = {int(u): v for u, v in base["groups"][pr]["roster"].items()}
        totals = Counter()
        for target, (j, key, side) in cases.items():
            active = {*ring, target}
            programme = D["commands"](ring, j)
            for armed in ("caught", "blank"):
                actual = group[f"{target}/{armed}"]
                opening = Counter(ring)
                start = dict(zip(ring, map(int, key), strict=True))
                start[src] = {"A": 2, "B": 0, "C": 1}[side]
                start[target] = 0
                enrolled = run(
                    [src] if armed == "caught" else [],
                    set(ring),
                    roster,
                    opening,
                    start,
                )
                assert enrolled == words(actual["opening"])
                if armed == "caught":
                    assert enrolled == words(archive[pr]["rows"][key][side])
                verify_job(actual["startingJob"], target, roster, opening, start)
                stages = actual["runs"]
                by_name = {}
                complete = {}
                for pattern in ARMS if armed == "caught" else ("AB", "BA"):
                    stock = opening.copy()
                    hand = start.copy()
                    joined = defaultdict(bytearray)
                    assert len(stages[pattern]) == 1 + len(pattern)
                    for t, (letter, stage) in enumerate(
                        zip("A" + pattern, stages[pattern], strict=True)
                    ):
                        start_state = [(stock[u], hand[u]) for u in active]
                        tape = run(programme[letter], active, roster, stock, hand)
                        assert tape == words(stage["words"])
                        verify_job(stage["job"], target, roster, stock, hand)
                        assert stock[target] == 1
                        if t == 0:
                            assert start_state != [(stock[u], hand[u]) for u in active]
                            continue
                        assert start_state == [(stock[u], hand[u]) for u in active]
                        issues = Counter(
                            {u: sum(e < 3 for e in tape.get(u, b"")) for u in active}
                        )
                        assert [issues[ring[(j + i) % 6]] for i in range(6)] == [
                            9,
                            6,
                            3,
                            3,
                            3,
                            6,
                        ]
                        assert issues[target] == 3 and len(tape[target]) == 6
                        assert sum(issues.values()) == 33
                        if letter in by_name:
                            assert by_name[letter] == tape
                        by_name[letter] = tape
                        for u, seq in tape.items():
                            joined[u].extend(seq)
                    complete[pattern] = {u: bytes(v) for u, v in joined.items()}
                assert by_name["A"][target] == by_name["B"][target]
                if armed == "caught":
                    neighbor = ring[j]

                    def incoming(tape, u):
                        return [roster[u][1][e - 3] for e in tape[u] if e >= 3]

                    assert incoming(complete["AB"], neighbor) != incoming(
                        complete["BA"], neighbor
                    )
                    totals["different_neighbour_order"] += 1
                    assert all(
                        Counter(complete["AB"][u]) == Counter(complete["BA"][u])
                        for u in complete["AB"]
                    )
                    totals["same_target_order"] += int(
                        complete["AB"][target] == complete["BA"][target]
                    )
                    if target == 33360903:
                        reader = 33358336
                        assert reader not in programme["A"]
                        a, b = (incoming(complete[p], reader) for p in ("AB", "BA"))
                        k = next(
                            k
                            for k, (x, y) in enumerate(zip(a, b, strict=True))
                            if x != y
                        )
                        n = sum(
                            e >= 3
                            for e in enrolled.get(reader, b"")
                            + words(stages["AB"][0]["words"]).get(reader, b"")
                        )
                        w = (n + k + 1, a[k], b[k])
                        assert w == (5, 32670721, 33363969)
                        witness = w
                    real = by_name
                else:
                    totals["blank_ready"] += int(
                        actual["startingJob"][0] == 2 and stages["AB"][0]["job"][0] == 1
                    )
                    totals["blank_matches_target_B"] += int(
                        by_name["B"][target] == real["B"][target]
                    )
        answer = dict(totals)
        assert answer == dict(
            different_neighbour_order=6,
            same_target_order=6,
            blank_ready=6,
            blank_matches_target_B=5,
        )
        if expected is not None:
            assert expected == answer
        expected = answer
    return {"centres": expected, "witness": witness}


if __name__ == "__main__":
    assert __debug__
    print(check())

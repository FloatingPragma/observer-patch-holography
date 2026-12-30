"""Rejoin the local capture and the two courier receipts on their own clocks."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parents[1] / "read.py"))
LAB = ("1574", "1573", "1571", "1569", "834", "839", "857")


def read_archive(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def check_delivery(route, bea, local, record, send):
    marks = {int(u): tuple(pair) for u, pair in record["preMarks"].items()}
    assert set(marks) == {1574, *route}
    for u in marks:
        if str(u) in local:
            assert list(marks[u]) == local[str(u)]["final"]["marks"]
    opening = (["paid", 1574, 1573],)
    pickup = (["grant", 1574], ["paid", 1574, 1569]) if send else (["grant", 1569],)
    actions = record["actions"]
    assert tuple(actions[: len(opening + pickup)]) == opening + pickup

    words = defaultdict(bytearray)
    stock = defaultdict(lambda: 1, {1574: 2})
    issues, incomes = Counter(), Counter()
    last_side = {}
    relays = iter(record["relays"])
    legs = iter(zip(route, route[1:]))
    leg = next(legs)
    for op, u, *dest in actions:
        if op == "grant":
            assert not dest and stock[u] == 1
            stock[u] += 1
            continue
        (v,) = dest
        assert op == "paid" and stock[u] >= 2 and v != bea
        side = SOURCE["contacts"](u).index(v)
        if u in last_side:
            assert side == (last_side[u] + 1) % 3
        last_side[u] = side
        incoming = sorted(
            h for h in SOURCE["contacts"](v) if not SOURCE["drains"](5, h)
        )
        words[u].append(31 * 8 + side)
        words[v].append(31 * 8 + 3 + incoming.index(u))
        stock[u] -= 1
        stock[v] += 1
        issues[u] += 1
        incomes[v] += 1
        if v in marks:
            marks[v] = tuple(map(max, marks[v], marks[u]))
            if v == 0:
                marks[v] = (local["0"]["final"]["credit"] + incomes[0], marks[v][1])
        if (u, v) == leg:
            payer, payee, debit, credit, *stamps = next(relays)
            assert (payer, payee) == leg
            assert stamps == [*marks[u], *marks[v]]
            if str(u) in local:
                assert debit == local[str(u)]["final"]["debit"] + issues[u]
            if str(v) in local:
                assert credit == local[str(v)]["final"]["credit"] + incomes[v]
            leg = next(legs, None)
    assert leg is None and next(relays, None) is None
    assert incomes[0] == 1
    assert record["pages"] == {str(u): data.hex() for u, data in words.items()}
    receipt = record["receipt"]
    assert receipt["kind"] == "credit" and receipt["clock"]["credit"] == marks[0][0]
    assert receipt["latestForeignCredit"] == marks[0][1]
    assert receipt["peer"] == ["2048", 1] and receipt["contact"][:2] == [["2048", 1], 0]
    return sum(a[0] == "grant" for a in actions), sum(issues.values())


def main():
    data = read_archive(HERE / "books.json.gz")
    prior = read_archive(HERE.parents[1] / "books.json.gz")
    arms, base, path = data["arms"], data["baseline"], data["courier"]
    q = SOURCE["METER"]["weights"]()
    donors = SOURCE["METER"]["donors"](q)
    assert (
        len(path) == len(set(path)) == 102
        and path[0] == 1569
        and path[-2:] == [4097, 0]
    )
    assert data["bea"] == 7 and 7 not in path
    assert base["1574"]["marks"] == [2643, 2657]
    assert len(base["1574"]["pages"]) == 10 and base["1574"]["pages"].count(0) == 1
    expected = {
        "original": (1, 284, 2658, 2671, 90, 192, 8),
        "opposite": (2, 274, 2658, 2671, 93, 195, 4),
        "same": (1, 250, 2655, 2668, 89, 191, 0),
        "zero": (0, 256, 2655, 2668, 89, 191, 0),
    }
    assert set(arms) == set(expected)
    for name, (sign, cut, ada, bea, grants, paid, upstream) in expected.items():
        arm = arms[name]
        donor = arm["donor"]
        assert donor == donors[name] and sign == q[donor // 2]
        track, dates, *_ = SOURCE["flight"](prior["arms"][name], q)
        assert arm["cut"] == cut
        assert track[cut - 1 : cut + 1] == [1571, 1574] and dates[cut - 1] == (
            2322,
            2320,
        )
        local = arm["local"]
        for station, report in local.items():
            u = int(station)
            contacts = []
            for p, v, (debit, credit) in zip(
                track[:cut], track[1 : cut + 1], dates[:cut], strict=True
            ):
                if p == u:
                    contacts.append(("paid", v, debit))
                if v == u:
                    contacts.append(("received", p, credit))
            assert contacts == [
                (op, peer, s["debit" if op == "paid" else "credit"])
                for op, peer, s in report["events"]
            ]
            assert report["final"] == (
                report["events"][-1][2] if contacts else base[station]
            )
            assert (
                report["entries"]
                == 1 + report["final"]["credit"] + report["final"]["debit"]
            )
        assert len(local["4097"]["events"]) == upstream
        target = local["1574"]
        assert target["entries"] == 4643 and len(target["events"]) == 1
        assert target["final"] == dict(
            base["1574"], credit=2320, stock=2, marks=[ada, bea]
        )
        send, refill = [arm["couriers"][k] for k in ("fromTarget", "refill")]
        assert send["preMarks"] == refill["preMarks"]
        assert send["actions"][3:] == refill["actions"][2:]
        assert check_delivery(path, 7, local, send, True) == (grants, paid)
        assert check_delivery(path, 7, local, refill, False) == (grants, paid - 1)
        assert send["receipt"] == dict(refill["receipt"], latestForeignCredit=bea)
        assert refill["receipt"]["latestForeignCredit"] == bea - 1
        print(
            f"donor {donor}, ternary {sign}, target marks {(ada, bea)}, Ada credit {ada + 1}:"
            f" foreign {bea} vs {bea - 1}, grants {grants} each, payments {paid} vs {paid - 1}"
        )

    for u in LAB:
        assert len({arm["local"][u]["journal"] for arm in arms.values()}) == 1
        assert arms["original"]["local"][u] == arms["opposite"]["local"][u]
        assert arms["same"]["local"][u] == arms["zero"]["local"][u]
        assert (arms["original"]["local"][u] != arms["same"]["local"][u]) == (
            u in {"1571", "1573", "1574"}
        )
    assert arms["same"]["couriers"] == arms["zero"]["couriers"]
    for mode in ("fromTarget", "refill"):
        high, other = [arms[n]["couriers"][mode] for n in ("original", "opposite")]
        assert (
            high != other
            and high["receipt"]["latestForeignCredit"]
            == other["receipt"]["latestForeignCredit"]
        )
    print(
        "All seven local reports and both entire messenger records coincide for the positive donor 10 and neutral donor 2."
    )


if __name__ == "__main__":
    assert __debug__
    main()

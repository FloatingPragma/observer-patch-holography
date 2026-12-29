"""Check dated bilateral tickets, support response and comparators using only local books."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def main():
    data = load(HERE / "books.json.gz")
    primary = load(HERE.parent / "books.json.gz")
    follow = run_path(str(HERE.parents[1] / "read.py"))["follow"]
    near = {int(u): v for u, v in data["near"].items()}
    priority = {int(u): v for u, v in data["priority"].items()}
    opening = {int(u): v for u, v in data["openingHand"].items()}
    traps, shell = set(data["traps"]), set(data["shell"])
    assert len(shell) == 54 and traps.isdisjoint(shell) and data["level"] == 202
    assert all(
        near[u] == v
        for u, v in ((int(k), v) for k, v in primary["near"].items())
        if u in near
    )
    assert all(
        priority[u] == v
        for u, v in ((int(k), v) for k, v in primary["priority"].items())
        if u in priority
    )
    assert set(data["records"]) == {"2/1", "2/2", "4/1", "4/2"}

    def phase(previous, net_stock, grants, pages):
        # Construct the opening of each local page and match the nth same-door
        # issue with the independently recorded nth same-payer receipt.
        sends, receives = Counter(), Counter()
        delta = Counter(grants)
        updated = previous.copy()
        for address, raw in pages.items():
            u = int(address)
            credit, debit, issues, words = raw
            old = previous.get(u, b"")
            assert sum(w >= 3 for w in old) == credit
            assert sum(w < 3 for w in old) == debit
            assert issues == [old.count(k) for k in range(3)]
            old_stock = int(u not in traps | shell) + net_stock[u]
            available = old_stock + grants.count(u)
            for w in bytes.fromhex(words):
                if w < 3:
                    assert w == (opening[u] + debit) % 3 and available >= 2
                    available -= 1
                    sends[u, near[u][w]] += 1
                    debit += 1
                    delta[u] -= 1
                else:
                    assert 3 <= w < 6
                    v = priority[u][w - 3]
                    assert u in near[v]
                    receives[v, u] += 1
                    available += 1
                    delta[u] += 1
            updated[u] = old + bytes.fromhex(words)
        assert sends == receives
        assert all(x >= 0 for x in delta.values())
        assert sum(delta.values()) == len(grants)
        ends = sorted((+delta).elements())
        assert len(set(ends)) == len(ends) and set(ends) <= traps | shell
        net_stock.update(delta)
        assert all(
            0 <= int(u not in traps | shell) + n <= 1 for u, n in net_stock.items()
        )
        return updated, ends, sends.total()

    for key, arms in sorted(data["records"].items()):
        inlet, size = map(int, key.split("/"))
        fork = data["forks"][str(inlet)]
        driver, catcher = {2: (1835, 1898), 4: (1875, 1962)}[inlet]
        target = [2027, 2026][:size]
        ref = primary["trials"][f"{2**size - 1}/{inlet}/0"]
        states, ambiguous, *_ = follow(ref, near, priority)
        assert len(states) == 1 and not ambiguous
        assert list(states[0][0]) == [catcher] + [2003][: size - 1] + [2002]
        comparison = {}
        for schedule, result in arms.items():
            pages = {}
            net_stock = Counter()
            phases = {
                "hit": [target + [driver]],
                "target-first": [target, [driver]],
                "driver-first": [[driver], target],
            }[schedule]
            for row, donors in zip(result["science"], phases, strict=True):
                assert row["donors"] == donors
                pages, catches, _ = phase(pages, net_stock, donors, row["pages"])
                expected = {driver: catcher, 2026: 2003, 2027: 2002}
                assert catches == sorted(expected[u] for u in donors)
            assert set(net_stock) <= set(
                map(int, primary["near"])
            )  # no science paid beyond original collar
            if schedule == "hit":
                assert {str(u): b.hex() for u, b in pages.items()} == ref["pages"]
            assert (
                sorted(
                    {
                        u
                        for u in pages
                        if pages[u] != bytes.fromhex(ref["pages"][str(u)])
                    }
                )
                == {"hit": [], "driver-first": [2000], "target-first": [fork]}[schedule]
            )
            assert {u: Counter(b) for u, b in pages.items()} == {
                int(u): Counter(bytes.fromhex(b)) for u, b in ref["pages"].items()
            }
            # The original nonlinear report also fires on both serial controls.
            assert (
                sum(w >= 3 for w in pages[fork]) >= 2 and bool(pages.get(fork ^ 1))
            ) == (size == 2)
            # A different history-dependent joint readout detects the joint hit.
            first_at_port = next(x for x in pages[2000] if x >= 3)
            first_at_fork = next(x for x in pages[fork] if x >= 3)
            order_mark = first_at_port == 4 and first_at_fork == {2: 3, 4: 4}[inlet]
            assert order_mark == (schedule == "hit")
            assert (order_mark and bool(pages.get(fork ^ 1))) == (
                size == 2 and schedule == "hit"
            )
            science_stock = net_stock.copy()
            for mode, probe in result["probe"].items():
                net_stock = science_stock.copy()
                prior = pages
                donors = {
                    "left": [fork],
                    "right": [fork ^ 1],
                    "both": [fork, fork ^ 1],
                    "earlier-pulse": [fork, fork ^ 1],
                }[mode]
                if mode == "earlier-pulse":
                    assert probe["early"] == result["probe"]["both"]["read"]
                    prior, _, _ = phase(prior, net_stock, donors, probe["early"])
                else:
                    assert not probe["early"]
                _, ends, count = phase(prior, net_stock, donors, probe["read"])
                if mode == "left":
                    assert count == 22
                if mode == "right":
                    assert count == {1: 14, 2: 8}[size]
                if mode == "both":
                    assert count == {1: 36, 2: 30}[size]
                if schedule == "hit":
                    comparison[mode] = (ends, count)
            assert result["probe"] == arms["hit"]["probe"]
        assert comparison["both"][0] == sorted(
            comparison["left"][0] + comparison["right"][0]
        )
        assert set(comparison["both"][0]).isdisjoint(comparison["earlier-pulse"][0])
        assert arms["hit"]["nextLane"] == arms["driver-first"]["nextLane"]
        print(
            key,
            "both probes",
            comparison["both"],
            "after preceding pulses",
            comparison["earlier-pulse"],
        )
    print("All 12 science preparations and 48 fresh probe exposures pair at both ends.")


if __name__ == "__main__":
    assert __debug__
    main()

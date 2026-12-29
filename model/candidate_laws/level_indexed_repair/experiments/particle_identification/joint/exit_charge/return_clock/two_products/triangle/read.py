"""Match each pair of paid ports to its two independent changes of holding."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PAIR = runpy.run_path(str(HERE.parent / "read.py"))
BASE, RET, decode = (PAIR[k] for k in ("BASE", "RET", "decode"))


def main():
    data = BASE["load"](HERE / "books.json.gz")
    old = BASE["load"](HERE.parent / "books.json.gz")
    ring, rim = data["ring"], data["rim"]
    sites = ring + rim
    weights = RET["effective_meter"](sites)
    q = dict(zip(sites, weights, strict=True))
    src = ring[2]
    assert len(data["groups"]) == 2
    for i, (group, previous) in enumerate(
        zip(data["groups"], old["groups"], strict=True)
    ):
        roster, cases = group["roster"], group["cases"]
        assert len(cases) == 9 and (old["ring"], old["rim"]) == (ring, rim)
        ports = roster[str(src)][0]
        assert ports == [ring[3], rim[2], ring[1]]
        assert [q[u] for u in ports] == [F(-1, 3), 1, F(1, 3)]
        assert cases["2/2"] == previous["cases"]["2/pair"]
        paid_pairs = set()
        for door in range(3):
            base = cases[f"{door}/0"]["cold"]
            for u in sites:
                if u != src:
                    assert base[str(u)] == cases["2/0"]["cold"][str(u)]
            for count in range(3):
                row = cases[f"{door}/{count}"]
                assert row["cold"] == base and row["grants"] == [src] * count
                cuts, _ = BASE["track"](row, roster, sites, weights)
                assert len(cuts) == len(row["cuts"]) + 1
                if not count:
                    assert cuts == [({}, {})]
                    continue
                first = row["cuts"][0]
                outgoing = [(door + j) % 3 for j in range(count)]
                payees = [ports[j] for j in outgoing]
                assert list(bytes.fromhex(first["entries"][str(src)])) == outgoing
                traffic, credits = decode(first["entries"], roster)
                assert traffic == Counter(
                    (src, v) for v in payees
                ) and credits == Counter(payees)
                readings = BASE["PRICES"](first["panel"], roster, traffic, credits)
                assert readings[src] == (1, (door + count) % 3)
                assert all(readings[v][0] == 1 + int(v in ring) for v in payees)
                remnant = count * q[src] - sum(q[v] for v in payees)
                inv = {v: q[v] for v in payees}
                if remnant:
                    inv[src] = remnant
                assert cuts[1] == (inv, dict.fromkeys(payees, 1))
                if count == 2:
                    paid_pairs.add(frozenset(outgoing))
                    assert remnant == (0, F(-2, 3), F(2, 3))[door]
                    if not i:
                        print(
                            outgoing,
                            "recipients",
                            payees,
                            "source signed change",
                            remnant,
                        )
        assert len(paid_pairs) == 3
    assert 1 - 2 * F(1, 10) ** 2 == F(49, 50)


if __name__ == "__main__":
    main()

"""Read grants and signed tickets independently, then count the two authorized books."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from math import log, isclose
from pathlib import Path

HERE = Path(__file__).resolve().parent


def raw(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def entropy(p):
    return -sum(x * log(x) for x in p if x)


def posting(roster, grants, *panels):
    balances = Counter(grants)
    debits = Counter()
    issues = Counter()
    receipts = Counter()
    for rows in panels:
        for key, s in rows.items():
            u = int(key)
            for w in bytes.fromhex(s):
                assert w < 6
                if w < 3:
                    v = roster[key]["doors"][w]
                    assert v is not None
                    issues[u, v] += 1
                    debits[u] += 1
                    balances[u] -= 1
                else:
                    v = roster[key]["incoming"][w - 3]
                    assert v is not None
                    receipts[v, u] += 1
                    balances[u] += 1
    assert receipts == issues
    return balances, {k: v % 3 for k, v in debits.items() if v % 3}, issues


def readbit(roster, row, target, hub):
    key = str(target)
    c = 0
    out = []
    for w in bytes.fromhex(row["pre"].get(key, "") + row["probe"][key]):
        if w < 3:
            out.append(c)
        else:
            assert roster[key]["incoming"][w - 3] == hub
            c += 1
    assert len(out) == 1 and out[0] in (1, 2)
    return out[0] - 1


def common(p):
    # Bipartite connected components give the maximal shared deterministic symbol.
    unseen = {(i, s) for i in range(2) for s in range(2)}
    masses = []
    while unseen:
        group = {unseen.pop()}
        last = set()
        while group != last:
            last = group.copy()
            for (a, b), n in p.items():
                pair = {(0, a), (1, b)}
                if n and group & pair:
                    group |= pair
        unseen -= group
        masses.append(sum(n for (a, _), n in p.items() if (0, a) in group))
    return entropy(masses)


def verify_delivery(row, report):
    roster = report["rosters"]
    keys = set()
    for key, case in report["cases"].items():
        path = case["path"]
        j = path.index(0)
        sides = path[j - 1], path[j + 1]
        marker = case["marker"]
        assert set((*sides, marker)) == set(roster["0"]["incoming"])
        local = tuple(
            readbit(row["rosters"], row["cases"][key], g[0], h)
            for g, h in zip(row["groups"], row["hubs"])
        )
        assert tuple(v - 1 for v in case["coupons"]) == local
        for mode, books in case["arms"].items():
            # Frame ending in a distinct third payer on 0's own measured clock.
            peers = [
                roster["0"]["incoming"][w - 3]
                for w in bytes.fromhex(books["0"])
                if 3 <= w < 6
            ]
            assert peers[-1] == marker and peers.count(marker) == 1
            pair = tuple(peers[:-1].count(h) - 1 for h in sides)
            assert pair == (local if mode == "honest" else (local[0], 0))
            # Sender and receiver counters for every nonabsorbed reporting ticket.
            issued, received = Counter(), Counter()
            for home, raw_words in books.items():
                v = int(home)
                for w in bytes.fromhex(raw_words):
                    assert w < 6
                    if w < 3:
                        n = roster[home]["doors"][w]
                        if n is not None:
                            issued[v, n] += 1
                    else:
                        n = roster[home]["incoming"][w - 3]
                        received[n, v] += 1
            assert issued == received
            if mode == "honest":
                keys.add(pair)
    assert len(keys) == 4


def main():
    data = raw("books.json.gz")
    delivery = raw("delivery.json.gz")
    for width, row in data.items():
        verify_delivery(row, delivery[width])
        hubs, groups, roster = row["hubs"], row["groups"], row["rosters"]
        targets = sum(groups, [])
        voters = [g[0] for g in groups]
        assert len(set(hubs + targets)) == 8
        base = row["cases"]["00"]
        ledger = posting(roster, targets + hubs, base["pre"], base["probe"])
        assert ledger[0].total() == 8 and sum(ledger[2].values()) == 4
        for key, c in row["cases"].items():
            bits = list(map(int, key))
            grants = []
            expected = {}
            for h, g, known, b in zip(hubs, groups, row["isolated"], bits, strict=True):
                grants += [h] * 3 if b else g
                if b:
                    expected.update(known)
            assert (
                c["pre"] == expected and c["probe"] == base["probe"] and c["loss"] == 0
            )
            assert (
                posting(roster, grants + hubs, c["pre"], c["probe"])[:2] == ledger[:2]
            )
            assert [readbit(roster, c, v, h) for v, h in zip(voters, hubs)] == bits
        for miss, t in row["controls"].items():
            grants = [v for v in targets if str(v) != miss]
            other = posting(roster, hubs + grants, row["blank"], t["late"])
            assert (other[:2] == ledger[:2]) == t["same"] == (miss == "full")
            assert t["loss"] == 0 and other[0].total() == len(grants) + 2
        byhome = {
            u for c in row["cases"].values() for q in ("pre", "probe") for u in c[q]
        }
        marginals = None
        for n, slots in enumerate(row["blocks"]):
            q = F(n, 4)
            assert Counter(slots) == Counter(
                {
                    k: m
                    for k, m in zip(("00", "01", "10", "11"), (n, 4 - n, 4 - n, n))
                    if m
                }
            )
            views = [
                Counter(
                    row["cases"][k]["pre"].get(u, "")
                    + row["cases"][k]["probe"].get(u, "")
                    for k in slots
                )
                for u in sorted(byhome)
            ]
            if marginals is None:
                marginals = views
            assert views == marginals
            outcomes = Counter(
                tuple(
                    readbit(roster, row["cases"][k], v, h) for v, h in zip(voters, hubs)
                )
                for k in slots
            )
            p = {(a, b): F(outcomes[a, b], 8) for a in range(2) for b in range(2)}
            joint = entropy(p.values())
            info = 2 * log(2) - joint
            assert isclose(joint, log(2) + entropy([q, 1 - q]))
            assert isclose(common(p), log(2) if n in (0, 4) else 0, abs_tol=1e-12)
            p0 = {pair: (F(3, 8) if pair[0] == pair[1] else F(1, 8)) for pair in p}
            energy = -sum(x * log(p0[pair]) for pair, x in p.items())
            remainder = sum(
                t * log(t / u) for t, u in zip((q, 1 - q), (F(3, 4), F(1, 4))) if t
            )
            assert isclose(energy - joint, remainder, abs_tol=1e-12)
            print(
                width,
                str(q),
                f"Hjoint={joint:.6f} I={info:.6f} common={common(p):.6f} D={remainder:.6f}",
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

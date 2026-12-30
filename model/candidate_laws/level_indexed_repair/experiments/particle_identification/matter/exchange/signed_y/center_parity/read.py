"""Read the two-body exchange parity from C alone, then check against both endpoints."""
from collections import Counter
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def contacts(cut, roster):
    issues, receipts = Counter(), Counter()
    for site, tape in cut.items():
        u = int(site)
        for k in bytes.fromhex(tape):
            assert k < 6
            v = roster[site][int(k >= 3)][k % 3]
            assert v is not None
            if k < 3:
                issues[u, v] += 1
            else:
                receipts[v, u] += 1
    assert issues == receipts
    return list(issues.elements())


def central_read(c, leaves, branches, words, roster):
    """A bit per passage; branch inventory also suffices for a subdivided arm."""
    occupants = Counter(branches)
    waiting = None
    swaps = crossings = 0
    for k in words:
        assert k < 6
        leaf = leaves.index(roster[str(c)][int(k >= 3)][k % 3])
        if k >= 3:
            if waiting is not None:
                return None
            assert occupants[leaf] > 0
            occupants[leaf] -= 1
            waiting = leaf
        else:
            assert waiting is not None and occupants.total() == 1
            other, = occupants.elements()
            swaps ^= (waiting <= other) != (leaf <= other)
            crossings ^= waiting != leaf
            occupants[leaf] += 1
            waiting = None
    assert waiting is None and occupants == Counter(branches)
    return crossings, swaps


def closed_words(roster, a, c, t, d):
    """Every initial door and every next willing payer, up to first exit or collision."""
    sites = (a, c, t, d)
    lengths, distinct = Counter(), {}
    for opening in product(range(3), repeat=4):
        hand = dict(zip(sites, opening, strict=True))

        def visit(at, word):
            for index, u in enumerate(at):
                k = hand[u]
                v = roster[str(u)][0][k]
                if v not in sites or v == at[1-index]:
                    continue
                next_at = (v, at[1]) if index == 0 else (at[0], v)
                next_word = word + ((u,v),)
                if set(next_at) == {a,t}:
                    paid = [y for x,y in next_word if x == c]
                    heard = [x for x,y in next_word if y == c]
                    bit = sum(x != y for x,y in zip(heard, paid, strict=True)) % 2
                    assert bit == int(next_at != (a,t))
                    lengths[len(next_word),bit] += 1
                    distinct[next_word] = bit
                hand[u] = (k + 1) % 3
                visit(next_at, next_word)
                hand[u] = k
        visit((a,t), ())
    assert lengths == {(2,0):18, (4,0):6, (6,0):3, (6,1):1}
    assert len(distinct) == 8 and sum(distinct.values()) == 1
    return sum(lengths.values()), len(distinct)


def main():
    data = json.loads((HERE / "tickets.json").read_bytes())
    for run in data["runs"]:
        roster = run["roster"]
        for i in (1,4):
            a,c,t = data["ring"][i-1:i+2]
            d, deep = data["rim"][i], data["ring"][(i+2)%6]
            leaves = [a,t,d]
            firsts = []
            outcomes = {}
            for name in ("exchange", "same_first", "long_arm", "free"):
                row = run["trials"][f"{i}/{name}"]
                origins = row["origins"]
                assert origins == [a, deep if name == "long_arm" else t]
                cuts = row["cuts"]
                center = b"".join(bytes.fromhex(cut.get(str(c), "")) for cut in cuts)
                paths = [contacts(cut, roster) for cut in cuts]
                parity = central_read(c, leaves, [0,1], center, roster)
                if name == "free":
                    assert sorted(roster[str(c)][1][k-3] for k in center[:2]) == sorted((a,t))
                    assert all(3 <= k < 6 for k in center[:2]) and parity is None
                    continue
                at = origins.copy()
                for ((u,v),) in paths:
                    assert u in at and v not in at
                    at[at.index(u)] = v
                assert set(at) == set(origins) and parity[1] == int(at != origins)
                outcomes[name] = parity
                if name != "long_arm":
                    firsts.append(center[:2])
                    paid = Counter(e for cut in paths for e in cut)
                    assert paid == Counter((u,v) for site in leaves for u,v in ((site,c),(c,site)))
            assert firsts[0] == firsts[1]
            assert outcomes == {"exchange":(1,1), "same_first":(0,0), "long_arm":(1,0)}
            print(f"C {c}: exchange 1, same first receipt 0, long arm 0 (three crossings), "
                  f"free launch shares C. {closed_words(roster,a,c,t,d)} closed occurrences / distinct words.")
    assert len(data["runs"]) == 2


if __name__ == "__main__":
    main()

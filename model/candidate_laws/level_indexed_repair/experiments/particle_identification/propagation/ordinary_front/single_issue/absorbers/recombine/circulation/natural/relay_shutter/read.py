"""Follow signed contact ordinals at six local observers, including after intervention."""

from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
CAL = run_path(str(HERE.parent / "read.py"))


class Books:
    def __init__(self, raw, chart):
        self.entries = {}
        self.credits = {}
        self.opposites = defaultdict(dict)
        for home, words in raw.items():
            counts = Counter()
            events = []
            self.credits[home] = []
            credit = debit = 0
            doors, inlets = chart[home]
            for i, w in enumerate(words):
                mark, code = divmod(w, 8)
                if code < 3:
                    p, q = home, doors[code]
                    debit += 1
                    inc = False
                else:
                    p, q = inlets[code - 3], home
                    credit += 1
                    inc = True
                    self.credits[home].append(i)
                counts[p, q, inc] += 1
                ev = (p, q, counts[p, q, inc], mark, credit, debit)
                events.append(ev)
                assert inc not in self.opposites[ev[:3]]
                self.opposites[ev[:3]][inc] = (home, i)
            self.entries[home] = events
        for (p, q, k), pair in self.opposites.items():
            if p in raw and q in raw:
                assert set(pair) == {False, True}
                assert self.at(pair[False])[3] == self.at(pair[True])[3]

    def at(self, node):
        return self.entries[node[0]][node[1]]

    def follow(self, ring, index):
        entries = []
        for p, q in pairwise((*ring, ring[0])):
            if index >= len(self.entries[p]):
                return entries
            curr = self.entries[p][index]
            if curr[:2] != (p, q):
                return entries
            _, arr = self.opposites[curr[:3]][True]
            entries.append((index, arr))
            index = arr + 1
        return entries

    def incoming(self, u, n):
        if n > len(self.credits[u]):
            return None
        pos = self.credits[u][n - 1]
        return self.entries[u][pos]

    def signature(self, u, n):
        entry = self.incoming(u, n)
        if entry is None:
            return None
        stamp = entry[:4]
        pair = self.opposites[entry[:3]]
        return (*stamp, self.at(pair[False])[5] if False in pair else None, n)


def main(radius):
    row = json.loads(gzip.decompress((HERE / f"radius{radius}.json.gz").read_bytes()))
    ring = tuple(row["ring"])
    chart = row["charts"]
    assert len(ring) == len(set(ring)) == 6 and CAL["faces_of"](tuple(map(int, ring)))[
        0
    ] == tuple(map(int, ring))
    for h in ring:
        peers = tuple(str(v) for v in CAL["PEERS"](int(h)))
        assert all(p is None or p == q for p, q in zip(chart[h][0], peers, strict=True))
    raw = {h: bytes.fromhex(x) for h, x in row["baseline"].items()}
    native = Books(raw, chart)
    anchor = ring[0]
    assert len(native.credits[anchor]) == {50: 1207, 150: 1679}[radius]
    candidates = {}
    for k, evt in enumerate(native.entries[anchor]):
        hops = native.follow(ring, k)
        if len(hops) == 6:
            d = evt[4]
            assert d not in candidates
            assert native.entries[anchor][hops[-1][1]][4] == d + 1
            candidates[d] = (k, hops)
    assert set(candidates) == {int(s) for s in row["events"]}
    for date, (idx, hops) in candidates.items():
        entry = row["events"][str(date)]
        assert (
            idx >= entry["start"][anchor]
            and native.entries[anchor][entry["start"][anchor] - 1][4] == date
        )
        source = native.entries[anchor][idx]
        assert native.entries[anchor][idx - 1][1] == anchor
        assert 4 + source[4] - (source[5] - 1) == 2
        original = native.signature(anchor, date + 1)
        results = []
        common_receipts = []
        for j, g in enumerate(entry["gates"]):
            u = ring[j + 1]
            assert g["hop"] == j + 1 and len(hops) == 6
            start, arr = hops[j]
            cut = g["lengths"]
            assert start < cut[ring[j]] and arr < cut[u] <= hops[j + 1][0]
            restored = {
                h: raw[h][: cut[h]] + bytes.fromhex(g["replaced"][h]) for h in ring
            }
            assert restored == raw
            held = {h: raw[h][: cut[h]] + bytes.fromhex(g["held"][h]) for h in ring}
            same_prefix = next(
                (
                    k
                    for k, (a, b) in enumerate(zip(raw[anchor], held[anchor]))
                    if a != b
                ),
                min(len(raw[anchor]), len(held[anchor])),
            )
            common_receipts.append(sum(x % 8 >= 3 for x in raw[anchor][:same_prefix]))
            assert held[anchor] != raw[anchor]
            branch = Books(held, chart)
            hop = len(branch.follow(ring, idx))
            after = branch.signature(anchor, date + 1)
            later = branch.opposites.get(original[:3], {}).get(True)
            replay_credit = branch.at(later)[4] if later else None
            if later:
                assert branch.signature(anchor, replay_credit)[:-1] == original[:-1]
            # Before the shutter the first credited relay's local holding is
            # opening stock four plus all of its signed receipts less its issues.
            before = native.entries[u][cut[u] - 1]
            balance = 4 + before[4] - before[5]
            nextjob = (
                branch.entries[u][cut[u]][:2]
                if cut[u] < len(branch.entries[u])
                else None
            )
            results.append(
                (
                    balance,
                    hop,
                    after == original,
                    None if after is None else after[0],
                    nextjob,
                    replay_credit,
                )
            )
        core = [
            (bal, hop, same, eventual) for bal, hop, same, _, _, eventual in results
        ]
        expected = {
            1206: [(2, j, False, None) for j in range(1, 6)],
            1467: [
                (2, 1, True, 1468),
                (2, 2, True, 1468),
                (2, 3, True, 1468),
                (3, 6, True, 1468),
                (2, 5, False, 1470),
            ],
            1494: [(2, j, True, 1495) for j in range(1, 6)],
        }
        assert core == expected[date]
        common = {
            1206: [1206] * 5,
            1467: [1469, 1469, 1470, 1473, 1467],
            1494: [1497, 1503, 1503, 1500, 1497],
        }
        assert common_receipts == common[date]
        print(
            radius,
            date,
            "intake stock; connected hops; original return; eventual original bond credit; next receipt; next relay issue/receipt",
            flush=True,
        )
        for j, (bal, hop, same, p, nxt, later) in enumerate(results, 1):
            print(
                j,
                bal,
                hop,
                same,
                later,
                None if p is None else p[-12:],
                None
                if nxt is None
                else tuple(v[-12:] if v is not None else None for v in nxt),
            )
        yield date, results


if __name__ == "__main__":
    assert __debug__
    for width in (50, 150):
        list(main(width))

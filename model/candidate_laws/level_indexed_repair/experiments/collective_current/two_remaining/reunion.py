"""Reconstruct the controlled replies from records of the unassisted meeting."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "reunion_run.py"))
meter = run_path(str(HERE / "moments.py"))
Y, X, Z, B = (lab[name] for name in ("Y", "X", "Z", "B"))


def ordinary():
    data = json.loads(gzip.decompress(lab["sample"]["FILE"].read_bytes()))
    blocks, = [w for level, seed, _, w in data if (level, seed) == (202, lab["SEED"])]
    pages = {int(u): r for u, r in blocks.items()}
    near = {u: meter["neighbours"](202, u) for u in pages}
    rows = {t: (books, new) for t, books, new in meter["snapshots"](near, pages)
            if 77 <= t <= 86}
    return near, rows, {u: bytes.fromhex(r[0]) for u, r in pages.items()}


def response(near, rows, panel, delay, taps):
    """Update differences in cumulative counts. Never read a funded copy."""
    extra, sent = Counter(), Counter()
    changes = []
    cuts = []
    for t in range(78, 87):
        before, _ = rows[t - 1]
        after, fresh = rows[t]
        if t == 78 + delay:
            for u, credit in taps:
                assert before[u].issues - before[u].balance == credit
                extra[u] += 1
        issued = {}
        # Compute every change before crediting the other lane.
        for u in extra.keys() | sent.keys():
            if u % 2 == t % 2:
                continue
            n = len(fresh[u])
            used = sent[u]
            left = 3 - after[u].balance
            sent[u] = min(used + 3 - n, extra[u] + left)
            count = n + sent[u] - used
            assert sent[u] >= 0 and 0 <= count <= 3
            issued[u] = tuple(near[u][(before[u].last + used + 1 + j) % 3]
                              for j in range(count))
        incoming = {}
        for u, ordered in issued.items():
            for v in set(fresh[u]) | set(ordered):
                delta = int(v in ordered) - int(v in fresh[u])
                if v == -1 or delta == 0:
                    continue
                assert v in near
                extra[v] += delta
                changes.append((t, u, v, delta))
                payers = incoming.setdefault(v, set(fresh[v]))
                if delta < 0:
                    payers.remove(u)
                else:
                    assert u not in payers
                    payers.add(u)
        assert all(n >= 0 for n in extra.values())
        readings = {}
        for u in panel:
            if u % 2 != t % 2:
                readings[u] = bytes(near[u].index(v) for v in issued.get(u, fresh[u]))
            else:
                order = sorted(v for v in near[u] if v != -1)
                readings[u] = bytes(3 + order.index(v)
                                    for v in sorted(incoming.get(u, fresh[u])))
        cuts.append(readings)
    return cuts, changes


def credit(word, slot, ticket):
    """Credit of a directed ticket from one receiver's unsliced book."""
    receipts = [v for v in word if v >= 3]
    return [i for i, v in enumerate(receipts, 1) if v == slot + 3][ticket - 1]


def score(raw):
    near, rows, original = ordinary()
    assert near[Y] == (Z, X, B)
    head = {int(u): bytes.fromhex(w) for u, w in raw["head"].items()}
    assert len(head) == 16 and {Z, X, B, Y} <= head.keys()
    for u, word in head.items():
        book = rows[77][0][u]
        assert word == original[u][:2 * book.issues - book.balance]
        assert max(original[u]) <= 5  # This window has no source marks.
    assert raw["copies"].keys() == lab["SETTINGS"].keys()
    totals = Counter()
    table = {}
    for key, (delay, taps) in lab["SETTINGS"].items():
        forecast, changes = response(near, rows, head, delay, taps)
        cuts = [{int(u): bytes.fromhex(w) for u, w in row.items()}
                for row in raw["copies"][key]]
        assert forecast == cuts
        totals["cuts"] += sum(map(len, cuts))
        totals["words"] += sum(len(w) for row in cuts for w in row.values())
        if key == "ordinary":
            assert not changes
        books = head.copy()
        arrivals = []
        for i, row in enumerate(cuts):
            # Match every issue of Y to the receiver and its directed ordinal.
            if i % 2 == 0:
                for k, v in enumerate(near[Y]):
                    slot = sorted(near[v]).index(Y) + 3
                    assert books[Y].count(k) == books[v].count(slot)
                    assert row[Y].count(k) == row[v].count(slot)
                    if i == 4:
                        arrivals.append(int(slot in row[v]))
            for u, w in row.items():
                books[u] += w
                if key == "ordinary":
                    assert books[u] == original[u][:len(books[u])]
        reply = credit(books[Z], sorted(near[Z]).index(Y), 40)
        assert reply == 121 - arrivals[0]
        table[key] = (tuple("".join(map(str, cuts[i][Y])) for i in (4, 6, 8)),
                      tuple(arrivals), reply)

    for name in ("early", "next", "late"):
        names = ["ordinary", name + "L", name + ("R" if name != "late" else "L"), name + "LR"]
        actual = [table[key] for key in names]
        assert [row[0][0] for row in actual] == (
            ["1", "12", "20", "201"] if name == "early" else ["1", "12", "12", "120"]
        )
        contrast = tuple(a - b - c + d for a, b, c, d in zip(*(row[1] for row in actual)))
        assert contrast == ((0, 1, -1) if name == "early" else (1, 0, -1))
    return totals, table


def report():
    return score(json.loads(gzip.decompress(lab["FILE"].read_bytes())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results, table = report()
    print(results)
    for name, row in table.items():
        print(name, row)

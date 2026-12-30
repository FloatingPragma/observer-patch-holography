"""Read echo dates from the same five buyers' incoming credits and signed tickets."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "read.py"))
load = W["load"]
SITES = (0, 1, 2, 4, 6)


def signed(raw, roster, sink):
    books = defaultdict(list)
    out = defaultdict(list)
    received = defaultdict(list)
    for k, z in raw.items():
        u = int(k)
        posts, inputs = roster[u]
        for j, c in enumerate(bytes.fromhex(z)):
            side, bit = c % 8, c // 8
            assert side < 6 and bit in (0, 1)
            if side < 3:
                v = posts[side]
                out[u, v].append((j, bit))
                books[u].append(("out", v, bit))
            else:
                v = inputs[side - 3]
                received[v, u].append((j, bit))
                books[u].append(("in", v, bit))
    assert set(received) == {edge for edge in out if edge[1] != sink}
    pairs = {}
    for (u, v), entries in received.items():
        for (j, m), (i, n) in zip(entries, out[u, v], strict=True):
            assert m == n
            pairs[v, j] = (u, i)
    return books, pairs


def passive(a, b, path, opening):
    if b not in path:
        return None
    at = path.index(b)
    ret = next((i for i in range(at + 1, len(path)) if path[i] == a), None)
    if ret is None:
        return None
    last = max(i for i in range(at) if path[i] == a)
    a0 = opening[SITES.index(a)]
    prior = a0 + path[1 : last + 1].count(a)
    a1 = a0 + path[1 : ret + 1].count(a)
    b1 = opening[SITES.index(b)] + path[1 : at + 1].count(b)
    assert a1 - prior == 1
    return (a0, prior, a1, b1), path[last : ret + 1], (at - last, ret - at)


def prices(panel):
    result = {}
    for arm, key in [("blank", "blank"), ("treated", "0/96")]:
        survey = panel["ruler"][key]
        for k in (24, 96):
            d = {u: W["debit_totals"](panel, survey[f"{u}/{k}"], u, k) for u in SITES}
            for u, v in combinations(SITES, 2):
                result[arm, k, u, v] = Fraction(
                    d[u][u] + d[v][v] - d[u][v] - d[v][u], 3 * k
                )
    return result


def main():
    package = load(HERE / "books.json.gz")
    roster = {int(u): row for u, row in package["roster"].items()}
    sink = package["sink"]
    paths = {}
    clocks = {}
    reachable = []
    work = load(HERE.parent / "bids.json.gz")["202/1477"]
    prices_at = prices(work)
    assert all(
        roster[int(u)] == v for u, v in work["roster"].items() if int(u) in roster
    )
    for key, row in package["routes"].items():
        arm, home = key.split("/")
        a = int(home)
        path = W["S"]["route"](a, row["books"], roster, sink)[0]
        paths[arm, a] = path
        assert row["trigger"] is None and row["release"][0] == a
        books, pairs = signed(row["books"], roster, sink)
        for b in SITES:
            if b == a:
                continue
            if b in path:
                reachable.append((arm, a, b))
            value = passive(a, b, path, row["opening"])
            if value:
                dates, journey, legs = value
                # The one mobile unit reconstructs one strict local sequence at
                # the turnaround: receive the probe, make the next issue.
                b_rx = next(i for i, w in enumerate(books[b]) if w[0] == "in")
                assert books[b][b_rx + 1][0] == "out"
                clocks[arm, a, b] = value
    trained = load(HERE.parents[1] / "training.json.gz")["202/1477"]
    held = load(HERE.parents[1] / "held.json.gz")["202/1477"]
    for a in (1, 2):
        tag = f"0/96/{a}"
        assert trained["trials"][tag][0] == package["routes"][f"blank/{a}"]["books"]
        assert held[tag] == package["routes"][f"treated/{a}"]["books"]
    assert len(paths) == 10 and len(clocks) == 10
    pairs0 = {(a, b) for x, a, b in clocks if x == "blank"}
    pairs1 = {(a, b) for x, a, b in clocks if x == "treated"}
    assert pairs0 == {(0, 2)}
    assert pairs1 == {
        (1, 2),
        (1, 4),
        (1, 6),
        (2, 1),
        (2, 6),
        (4, 1),
        (4, 2),
        (4, 6),
        (6, 1),
    }
    for a, b in combinations(SITES, 2):
        dates = []
        for arm in ("blank", "treated"):
            x = clocks.get((arm, a, b))
            y = clocks.get((arm, b, a))
            dates.append(tuple(r[0][2] - r[0][0] if r else None for r in (x, y)))
        print((a, b), dates, prices_at["treated", 96, a, b])
    assert min(clocks) == ("blank", 0, 2) and set(package["controls"]) == {"blank/0/2"}
    arm, a, b = min(clocks)
    control = package["routes"][f"{arm}/{a}"]
    trial = package["controls"]["blank/0/2"]
    dates, path, legs = clocks[arm, a, b]
    assert (
        dates == (0, 4, 5, 1)
        and path == [0, 7, 18, 9, 2, 9, 18, 7, 0]
        and legs == (4, 4)
    )

    def unmark(words):
        return {
            u: bytes(w % 8 for w in bytes.fromhex(z)).hex() for u, z in words.items()
        }

    assert trial["0/0"]["books"] == control["books"]
    reference = None
    for q in (0, 2):
        marked = trial[f"{q}/1"]
        sham = trial[f"{q}/0"]
        assert unmark(marked["books"]) == sham["books"]
        trigger = marked["trigger"]
        assert (
            trigger == sham["trigger"] and trigger["paid"] == q and trigger["at"] == 1
        )
        pth = W["S"]["route"](a, trigger["prefix"], roster, sink)[0]
        assert len(pth) - 1 == 42 and pth[-1] == b and pth.count(b) == 1
        books, links = signed(marked["books"], roster, sink)
        bword = books[b]
        assert bword[0] == ("in", 9, 0) and all(
            z[0] == "out" and z[2] == 1 for z in bword[1:]
        )
        assert len(bword[1:]) == 1 + q and bword[1] == ("out", 9, 1)
        target = next((a, i) for i, e in enumerate(books[a]) if e[0] == "in" and e[2])
        i = target[1]
        assert (i, sum(z[0] == "in" for z in books[a][: i + 1])) == (9, 5)
        # Reconstruct the first marked input used at every sender, all the way
        # back to B's genuinely new mark at its selected receipt.
        chain = [a]
        v, j = target
        while True:
            u, i = links[v, j]
            assert books[u][i][2] == 1
            chain.append(u)
            if u == b:
                assert i == 1
                break
            j = next(t for t in range(i) if books[u][t][0] == "in" and books[u][t][2])
            v = u
        assert chain[::-1] == [b, 9, 18, 7, a]
        signature = tuple(books[a])
        if reference is None:
            reference = signature
        else:
            assert signature == reference
    assert prices_at["blank", 24, 0, 2] == Fraction(5, 4) and prices_at[
        "blank", 96, 0, 2
    ] == Fraction(65, 48)
    # One launch gives a strict causal ordering even on a nonuniform caller clock.
    early = clocks["treated", 1, 6][0]
    late = clocks["treated", 1, 4][0]
    assert early[0] == late[0] and early[2] < late[2]
    for k in (24, 96):
        assert prices_at["treated", k, 1, 4] < prices_at["treated", k, 1, 6]
    limit = run_path(str(HERE.parent / "limit/read.py"))
    witness = load(HERE.parent / "limit/witness.json.gz")
    _, effect = limit["certify"](witness["levels"]["202"], witness["scale"])
    lo, hi, threshold = effect(1, 6, 4)
    assert lo <= hi < 0 and threshold == 2850
    return clocks, prices_at


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

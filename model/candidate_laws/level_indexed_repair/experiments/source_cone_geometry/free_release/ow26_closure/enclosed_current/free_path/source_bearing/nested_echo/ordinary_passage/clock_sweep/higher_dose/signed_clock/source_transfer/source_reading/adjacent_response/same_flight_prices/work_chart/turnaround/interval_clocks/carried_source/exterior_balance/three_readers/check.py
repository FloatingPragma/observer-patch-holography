"""Compare two free probe histories on the exterior balance. Standard library only."""
from collections import Counter
from pathlib import Path
from runpy import run_path

BANK = Path(__file__).resolve().parents[1]
METER = run_path(str(BANK / "read.py"))
SOURCE = METER["B"]
WORDS = {14: "040103020500040103020500", 31: "030104020500030104020500",
         46: "0401050203000401"}
# Route positions, counting paid transfers from the buyer. Entries are visits
# to the three readers, numbered separately within each released probe.
VISITS = {
    7: {14: [17, 19, 37, 191, 193, 217], 31: [20, 22, 36, 194, 196, 216],
        46: [21, 135, 139, 195]},
    52: {14: [12, 14, 32, 94, 188, 212], 31: [15, 17, 31, 189, 191, 211],
         46: [16, 142, 146, 190]},
}


def measured():
    # Verify the weighing, intervention and purchase receipts first.
    METER["read"]()
    actual = METER["archived"](BANK / "books.json.gz")
    prior = METER["archived"](BANK.parent / "books.json.gz")
    _, _, roster, sink, _ = SOURCE["F"]["F"]["PRIOR"]["input_opening"]()
    for extra in (prior["enrolled"], actual["roster"]):
        SOURCE["R"]["register"](roster, extra)
    reference = actual["cuts"]["at25"]["original"]["probes"]
    cases, controls = [], []
    paths = {}
    for label, arms in actual["cuts"].items():
        for arm, data in arms.items():
            # Both copies branch only after the same meters and suffix.
            # The only new outside admission is at the buyer.
            probes = data["probes"]
            withdrawn = label != "rest" and arm == "parked"
            for buyer in (7, 52):
                trial = probes[str(buyer)]
                assert trial["purchase"][0] == buyer and trial["purchase"][2] == 1
                books = trial["books"]
                path, _ = SOURCE["ROUTE"](buyer, books, roster, sink)
                visits = {u: [i for i, v in enumerate(path) if v == u] for u in WORDS}
                if withdrawn:
                    assert len(visits[46]) == 1 and path[-1] == 207
                    continue
                assert books == reference[str(buyer)]["books"] and path[-1] == 327
                assert visits == VISITS[buyer]
                for u, word in WORDS.items():
                    assert books[str(u)] == word
                # Check each of the four selected issues against the next receipt.
                for u, k, v, j in [(14, 2, 31, 1), (31, 1, 46, 1),
                                   (46, 4, 31, 5), (31, 6, 14, 6)]:
                    assert visits[u][k-1]+1 == visits[v][j-1]
                paths[buyer] = path
            (controls if withdrawn else cases).append((label, arm))
    assert len(cases) == 8 and set(controls) == {("first12", "parked"), ("at25", "parked")}
    print("Eight matching pairs. Two mobile withdrawals remove the third receipt at 46.")
    return paths, reference


def identity(r, issue):
    """Cancel the four matched flights at arbitrary event dates."""
    a = (r(14, 4)-issue(14, 2)) - (r(46, 3)-r(46, 1)) - (issue(31, 1)-r(31, 1))
    b = (issue(46, 4)-r(46, 3)) + (issue(31, 6)-r(31, 5)) - (r(14, 6)-r(14, 4))
    f = r(31, 1)-issue(14, 2) + r(46, 1)-issue(31, 1)
    d = r(31, 5)-issue(46, 4) + r(14, 6)-issue(31, 6)
    gap = r(14, 4)-r(46, 3)
    assert gap == a-f == b+d
    return a, b, f, d, gap


def compare(buyer, dates):
    def r(u, k):
        return dates[VISITS[buyer][u][k-1]]

    def issue(u, k):
        return r(u, k)+1  # for the integer controls only

    assert min(t-s for s, t in zip(dates, dates[1:])) >= 2
    return identity(r, issue)


def same_words(paths, reference, step=2):
    # Offsets t_52 - t_7 in units of one lower bound on receipt spacing.
    shifted = {104, 108, 110, 112, 137, 141, 145, 176, 180, 221, 223, 227, 270,
               48, 54, 75, 79, 81}
    left, right = (reference[str(u)]["books"] for u in (7, 52))
    common = {int(u) for u in left if left[u] == right.get(u)} - {7, 52}
    assert len(common) == 64 and shifted | WORDS.keys() <= common
    offset = {u: -110 if u in shifted else -104 if u == 14 else 0 for u in common}
    # One variable per common receipt. Other receipts can fill the intervening
    # gaps. Each edge gives a lower bound on the next variable in one book.
    landmarks, edges, dates = {}, [], {}
    for buyer, path in paths.items():
        n = Counter()
        seq = []
        for i, u in enumerate(path):
            if u in common:
                n[u] += 1
                key = u, n[u]
                dates[key] = 0
                seq.append((i, key, offset[u] if buyer == 52 else 0))
        landmarks[buyer] = seq
        edges.extend((p, q, j-i+x-y) for (i, p, x), (j, q, y) in zip(seq, seq[1:]))
    for _ in range(len(dates)):
        for p, q, delta in edges:
            dates[q] = max(dates[q], dates[p]+delta)
        if all(dates[q] >= dates[p]+delta for p, q, delta in edges):
            break
    else:
        raise AssertionError("Offsets failed on the two full paths")

    rows, samples = {}, {}
    for buyer, path in paths.items():
        anchors = {i: dates[key]+s for i, key, s in landmarks[buyer]}
        t = [0]*(len(path))
        t[0] = anchors[min(anchors)]-min(anchors)
        for i in range(1, len(t)):
            t[i] = anchors.get(i, t[i-1]+1)
        assert all(y > x for x, y in zip(t, t[1:]))
        rows[buyer] = [x*step for x in t]
        samples[buyer] = compare(buyer, rows[buyer])
    for u in common:
        # Each local issue follows its receipt by one, except that the final
        # catcher has no issue. The whole interval list transfers by translation.
        at7, at52 = ([t for v, t in zip(paths[k], rows[k]) if v == u] for k in (7, 52))
        assert all(y-x == step*offset[u] for x, y in zip(at7, at52, strict=True))
    a, b, f, d, g = samples[7]
    aa, bb, ff, dd, gg = samples[52]
    assert (a, b) == (aa, bb) and g == -gg == 52*step
    assert d-dd == ff-f == 104*step
    print("Matched clocks at 64 homes, flight floor", step-1, "gaps", g, gg)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    paths, reference = measured()
    # Verify both linear identities on a basis of the receipt and issue dates.
    for u, visits in VISITS[7].items():
        for k in range(1, len(visits)+1):
            def unit(v, j):
                return int((v, j) == (u, k))
            identity(unit, lambda v, j: 0)
            identity(lambda v, j: 0, unit)

    # Uniform payment and turn durations instead retain reciprocity.
    for buyer, path in paths.items():
        a, b, f, d, gap = compare(buyer, range(0, 2*len(path), 2))
        assert f == d == 2 and gap == (104 if buyer == 7 else -104)
        print("Fixed flights", buyer, "A and B", a, b, "gap", gap)
    for n in (2, 1001):
        same_words(paths, reference, n)

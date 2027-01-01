"""Time two sums of intervals from the gains observed at each receipt."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "route.py"))
A = run_path(str(HERE / "addition.py"))
B, W, V = R["B"], R["W"], R["V"]
OPENING = run_path(str(HERE.parents[1] / "drift/pulses/arrival.py"))["R"]["D"]["PEER"][
    "RAW"
]["opening"]["A"]
DIGEST = "073ab9dbab9f6d55f7ce2dca9fe6331678d0283f3f6fccd26b608381f0379271"
PARTNERS = {
    69: (12, 44, 46, 96, 98, 100, 178, 182),
    96: (5, 23, 25, 27, 65, 67, 69, 71),
}
TARGETS = {
    69: ((46, 48, 2), (84, 85, 1), (70, 73, -1), (82, 84, -1)),
    96: ((42, 43, 2), (71, 72, 1), (64, 67, -1)),
}
MATCH = {
    69: ((47, 71), (47, 83), (48, 72), (48, 84), (85, 73)),
    96: ((43, 66), (43, 67), (72, 65)),
}


def acquire():
    lab = run_path(str(HERE.parents[1] / "acquire.py"))
    n = lab["NATIVE"]
    arm = lab["SOURCE"]["A"]
    plan = A["EXTRA"]["orders"](n["SOURCE"][arm]["start"])["base"] + ((None, 54, 1),)
    for _, v, _ in plan:
        n["SOURCE"][arm]["collar"]["grants"].setdefault(str(v), 0)
    entry = R["R"]["T"]["F"]["archive"](HERE, "addition", R["DIGEST"])["base"][0]
    out = {}
    for u, partners in PARTNERS.items():
        for v in partners:
            for reverse in (False, True):
                readers = (v, u) if u % 2 else (u, v)
                row = n["record"](
                    reverse,
                    False,
                    readers=readers,
                    transfers={"base": plan},
                    arms=(arm,),
                )[arm]["base"]
                record = row.pop("front")
                assert entry == row and out.setdefault(f"{u}-{v}", record) == record
        print("registered", u, partners, flush=True)
    A["EXTRA"]["archive"]("increments", out)


def links(w, r):
    """Index each receipt by the number of receipts before its matching issue."""
    ports = {int(u): v for u, v in r["roster"].items()}
    words = {
        u: R["R"]["N"]["S"]["answer"](u, bytes.fromhex(OPENING.get(str(u), "")), ports)
        + w.get(u, ())
        for u in set(w) | set(map(int, OPENING))
    }
    sends = defaultdict(list)
    for u, word in words.items():
        n = 0
        for inc, v in word:
            if inc:
                n += 1
            else:
                sends[u, v].append(n)
    source = defaultdict(list)
    for u, word in words.items():
        count = Counter()
        for inc, v in word:
            if inc:
                source[u].append((v, sends[v, u][count[v]]))
                count[v] += 1
    return source


def gains(source, u, end):
    """All admissible partners' increments on each receipt, indexed from one."""
    reached = {}
    prior = {}
    rows = [Counter()]
    for n in range(1, end + 1):
        pending = [(u, n)]
        while pending:
            v, j = pending.pop()
            k = reached.get(v, 0)
            if j > k:
                assert j <= len(source[v])
                pending.extend(source[v][k:j])
                reached[v] = j
        current = {v: n for v, n in reached.items() if (v - u) % 2}
        rows.append(Counter(current) - Counter(prior))
        prior = current
    return rows


def times(w, r, u, basis):
    """Return the missing stops, or the target intervals that are free to vary."""
    needed = sorted({n for a, b, _ in TARGETS[u] for n in (a, b)})
    entries = B["entries"](w, r, u, needed)
    if any(w[u][i][0] for i in entries):
        return "open"
    unit = V["gaps"](u)[0]
    for a, b, m in TARGETS[u]:
        row = W["equation"]((u, a), (u, b))
        size = 4 if (u, a, b) == (96, 64, 67) else 2
        if W["reduce"](W["plus"](row, unit, -F(size, 4)), basis):
            return "free"
    return "forced"


def compare(w, r, u, g):
    """Compare the two multisets by one fixed receipt matching."""
    signs = Counter()
    sides = [Counter(), Counter()]
    amounts = []
    for a, b, k in TARGETS[u]:
        i, j = B["entries"](w, r, u, (a, b))
        for e in w[u][i:j]:
            signs[e] += k
        for t in range(a + 1, b + 1):
            sides[k < 0][t] += abs(k)
        # A local timer attaining the sharp bound when the words agree.
        if u == 69:
            ticks = sum(2 if e in ((0, 44), (1, 98)) else 1 for e in w[u][i:j])
        else:
            ticks = 4 * (b - a)
        amounts.append(ticks)
    left, right = zip(*MATCH[u])
    assert sides == [Counter(left), Counter(right)]
    if any(signs.values()):
        return "counts"
    for i, j in MATCH[u]:
        a, b = B["entries"](w, r, u, (i, j))
        if w[u][a - 1] != w[u][b - 1]:
            return "payer"
        if not g[i] <= g[j]:
            return "gains"
    return "sharp" if amounts == ({69: [4, 4, 6, 6], 96: [4, 4, 12]}[u]) else "bound"


def check_registration(r, u, g, peers):
    cut = r["start"][str(u)][0]
    assert cut == {69: 45, 96: 41}[u]
    for v, measured in peers.items():
        total = 0
        for n, row in enumerate(g[1:], 1):
            total += row[v]
            if n > cut:
                assert total == measured[n - cut - 1]


def base(w, r, u, g, native, basis):
    check_registration(r, u, g, {v: native[f"{u}-{v}"][str(u)] for v in PARTNERS[u]})
    expected = {
        (69, 47): {12: 3, 44: 2, 46: 3},
        (69, 48): {96: 3},
        (69, 85): {98: 2},
        (96, 43): {71: 2},
        (96, 72): {5: 2, 23: 2, 25: 4, 27: 3, 65: 3, 67: 4, 69: 2},
    }
    expected_right = {
        69: [[3, 3, 3], [3, 3, 3], [3], [3], [3]],
        96: [[4], [3], [5, 2, 5, 5, 4, 6, 2]],
    }
    for (lo, h), row in zip(MATCH[u], expected_right[u], strict=True):
        assert g[lo] == expected[u, lo] and set(g[lo]) <= set(PARTNERS[u])
        assert [g[h][v] for v in sorted(g[lo])] == row

    # One extra bit can fit these particular intervals. Credit the first
    # issue after the purchase by one extra unit. Prices in sixths of a unit.
    price = {
        69: {-44: 2, 44: 2, 96: 2, -98: 3, -96: 3, 98: 6},
        96: {-71: 3, 71: 3, -69: 4, -131: 4, 69: 4, 131: 4},
    }[u]
    first = next(i for i, x in enumerate(w[u]) if not x[0])

    def timed(a, b):
        i, j = B["entries"](w, r, u, (a, b))
        return sum(price[v if inc else -v] for inc, v in w[u][i:j]) + 6 * (
            i <= first < j
        )

    assert [timed(a, b) for a, b, k in TARGETS[u]] == (
        {69: [12] * 4, 96: [12, 12, 24]}[u]
    )
    if u == 69:
        assert timed(73, 75) == timed(82, 84) == 12
        # Check the positive control against the retained equations as well.
        weights = [(100, 20), (12, 87), (178, 10), (182, 17)]
        for a, b, n in ((59, 62, 4), (62, 84, 26), (73, 75, 4), (82, 84, 2)):
            row = W["equation"]((u, a), (u, b))
            assert not W["reduce"](W["plus"](row, V["gaps"](u)[0], -F(n, 4)), basis)
            assert (
                sum(g[j][v] * c for j in range(a + 1, b + 1) for v, c in weights)
                == 144 * n
            )
        assert sum(g[85][v] * c for v, c in weights) == 0


def main():
    native = R["R"]["T"]["F"]["archive"](HERE, "increments", DIGEST)
    assert set(native) == {f"{u}-{v}" for u in TARGETS for v in PARTNERS[u]}
    cache = {}
    outcomes = defaultdict(Counter)
    passed = defaultdict(set)
    for k, w, r, regs in R["read"]():
        if R["Z"]["stops"](w, r) != "111" or None in R["forward"](w, r):
            continue
        edges = R["include"](w, r)
        if edges is None:
            continue
        key = tuple(sorted(edges))
        if key not in cache:
            cache[key] = W["build"](edges)
        source = links(w, r)
        for u, v in [(69, 96), (96, 69)]:
            g = gains(source, u, {69: 85, 96: 72}[u])
            check_registration(r, u, g, {v: regs["96-69"][str(u)]})
            label = times(w, r, u, cache[key]), compare(w, r, u, g)
            outcomes[u][label] += 1
            if label == ("forced", "sharp"):
                passed[u].add(k)
            if k == "base":
                assert label == ("forced", "sharp")
                base(w, r, u, g, native, cache[key])
    assert "base" in passed[69] & passed[96]
    assert len(passed[69] & passed[96]) == 80
    print("Both observers meet the sharp bound on 80 purchases.")
    assert outcomes[69] == {
        ("forced", "sharp"): 93,
        ("forced", "counts"): 16,
        ("free", "counts"): 14,
        ("open", "payer"): 3,
    }
    assert outcomes[96] == {
        ("forced", "sharp"): 85,
        ("forced", "gains"): 28,
        ("open", "counts"): 11,
        ("free", "gains"): 2,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--repeat"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    if sys.argv[1:]:
        if sys.argv[1:] == ["--repeat"]:
            sys.argv.pop()
        acquire()
    else:
        main()

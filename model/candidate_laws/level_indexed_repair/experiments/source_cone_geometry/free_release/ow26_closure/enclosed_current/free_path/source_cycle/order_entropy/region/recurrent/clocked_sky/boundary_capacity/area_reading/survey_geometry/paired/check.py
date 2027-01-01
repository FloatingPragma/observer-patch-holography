"""Three disjoint selections of paid two-purchase trials on the Level 2 aperture."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import log, prod
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE.parent / "read.py"))
CENSUS = run_path(str(HERE.parents[1] / "common_receipts/forecast.py"))["census"]
SKY = HERE.parents[3]
SITES = G["SITES"]
WARM = G["SPEC"]["F"]["LAB"]["WARM"]
MARK = (33, 0)
HIT = (7, 0)
# A trial key is the four next doors before the first purchase, and its buyer.
SHIFT = {((0, 1, 2, 2), 33): 1, ((0, 0, 0, 2), 33): 1,
         ((0, 0, 2, 2), 33): -1, ((0, 1, 0, 2), 33): -1}


def census():
    panel, moves, paths, states, last = CENSUS()
    assert SITES == (0, 7, 33, 65) and len(states) == 54
    marked = {}
    for start in states:
        for buyer in SITES:
            if paths[start, buyer][0][-1] != MARK:
                continue
            after = moves[start][buyer]
            closing = last[after]
            marked[start, buyer] = closing
            assert (paths[after, 0][0][-1] == HIT) == (closing[:2] == (0, 2))
            if buyer != 33:
                assert closing[0] == 0
                continue
            # Check the signed-path identities on each single tree, before averaging.
            x, y = closing[:2]
            j = G["signed_spokes"](panel, [([33], MARK, closing)])[0, 33]
            assert (j[1][0], j[0][1], j[0][0], j[1][1]) == (
                x == 1, x == 0 and y != 2, x == 1 or y == 2, x == 0)
            assert (G["bond_mask"](closing, panel) & 3 == 3) == ((x, y) == (0, 2))
    assert len(marked) == 36 and SHIFT.keys() <= marked.keys()
    return panel, marked


def sample(panel, marked, path, length, copies, changed, shift=SHIFT):
    book = json.loads(gzip.decompress(path.read_bytes()))
    data = list(G["routes"](panel, book))
    assert len(data) == book["collector"] == len(book["funding"])
    assert [r[0] for r, _, _ in data[:len(WARM)]] == list(WARM)
    assert len(data) > len(WARM) + length
    tapes = [bytes.fromhex(word) for word in book["books"]]
    for tape in tapes:
        issues = [d for d in tape if d < 3]
        assert all(d == n % 3 for n, d in enumerate(issues))
    # Only the original eligibility census, opening and two payer names select a trial.
    pool = defaultdict(list)
    for i in range(len(WARM), len(WARM) + length):
        start = tuple((d + 1) % 3 for d in data[i-1][2])
        key = start, data[i][0][0]
        if key in marked and data[i+1][0][0] == 0:
            pool[key].append(i)
    assert pool.keys() == marked.keys()
    trials, used = [], set()
    for key, choices in pool.items():
        take = copies + changed * shift.get(key, 0)
        assert 0 <= take <= len(choices)
        for i in choices[:take]:
            assert not used.intersection((i, i+1))
            used.update((i, i+1))
            _, mark, closing = data[i]
            assert mark == MARK and closing == marked[key]
            words = tuple(t[a:b] for t, a, b in zip(
                tapes, book["cuts"][i-1], book["cuts"][i], strict=True))
            # The probe's terminal ticket is read separately, after selection.
            probe = tuple(t[a:b] for t, a, b in zip(
                tapes, book["cuts"][i], book["cuts"][i+1], strict=True))
            hit = 0 in probe[1]
            assert hit == (data[i+1][1] == HIT)
            # Erase just one distinction in the probe. Keep all receipt bytes.
            merged = probe[0], probe[1].replace(bytes([1]), bytes([0])), *probe[2:]
            trials.append((key, data[i], words, hit, merged))
    assert len(trials) == copies * 36
    return trials


def freq(values):
    c = Counter(values)
    return {k: Q(n, c.total()) for k, n in c.items()}


def controls(trials):
    # Include the opening, complete signed word and closing jointly at each home.
    local = [freq((s[i], w[i], c[i]) for (s, _), (_, _, c), w, _, _ in trials)
             for i in range(4)]
    routes = freq(tuple(r) for _, (r, _, _), *_ in trials)
    merged = freq((words, probe) for _, _, words, _, probe in trials)
    return local, routes, merged


def entropy_product(counts):
    # exp(-N H), so comparison at the same N is exact.
    return prod(Q(n, counts.total()) ** n for n in counts.values() if n)


def obstruction(panel, marked):
    # Continue the measured four-setting shift linearly. Coefficients are
    # conditional on donor 33. A unit shift here changes each cell by one,
    # before restricting the parameter to [-1/21, 1/21].
    masks = {k: G["bond_mask"](c, panel) for k, c in marked.items() if k[1] == 33}
    assert len(masks) == 21
    slope = [sum(SHIFT.get(k, 0) for k, m in masks.items() if m & b == b)
             for b in range(8)]
    assert slope == [0, 0, 0, -1, 0, 1, 0, 0]
    # delta has the opposite sign from SHIFT. The residual is quadratic,
    # since one covariance is constant, the other two affine.
    x, y = Q(11, 21), Q(3, 7)
    for delta in (-Q(1, 21), Q(0), Q(1, 21)):
        a, b, c = x*y - Q(1, 7) - delta, x*x - Q(5, 21) + delta, x*y - Q(1, 7)
        center = x*x*y - x*c - y*b - x*a
        residual = (Q(1, 21) - center)**2 - 4*a*b*c
        assert residual == delta * (1036*delta - 64) / 3087
    assert Q(64, 1036) > Q(1, 21)


def check(panel, trials, base, changed):
    assert controls(trials) == controls(base)
    n = len(trials)
    copies = n // 36
    hits = sum(t[3] for t in trials)
    dp = Q(hits, n) - Q(10, 36)
    assert dp == -Q(changed, n)
    for _, (_, _, closing), _, hit, _ in trials:
        assert hit == (closing[:2] == (0, 2))
    pairs = Counter(t[1][2][:2] for t in trials)
    ref = Counter(t[1][2][:2] for t in base)
    assert [ref[x, y] for x in range(3) for y in range(3)] == [7,7,10,3,3,0,2,2,2]
    delta = {(0,0): 1, (0,2): -1, (2,0): -1, (2,2): 1}
    assert pairs == Counter({k: v * copies + changed * delta.get(k, 0) for k,v in ref.items()})
    reference = Counter({k: v * copies for k,v in ref.items()})
    # The predicted modular term from probe counts equals the ratio of price products.
    price_ratio = prod(Q(n, reference[k]) ** (pairs[k] - reference[k]) for k in ref)
    assert price_ratio == Q(10, 7) ** (10 * copies - hits)
    ratio = entropy_product(reference) / entropy_product(pairs)
    assert (ratio > 1) - (ratio < 1) == (0 if not changed else (1 if copies == 2 else -1))
    assert price_ratio >= ratio
    print(f"{hits}/{n} hits, modular term {log(price_ratio)/n:.10f}, "
          f"entropy change {log(ratio)/n:.10f}, relative entropy {log(price_ratio/ratio)/n:.10f}")

    donor = [t[1] for t in trials if t[0][1] == 33]
    assert len(donor) == 21 * copies
    bonds = Counter(G["bond_mask"](c, panel) for _, _, c in donor)
    j = G["signed_spokes"](panel, donor)[0, 33]
    shift = dp / Q(21, 36)
    assert j[0][1] == Q(2,7) - shift and j[1][0] == Q(2,7)
    assert (j[0][0], j[1][1], j[2][2]) == (Q(11,21), Q(3,7), Q(11,21))
    assert Q(bonds[7], len(donor)) == Q(1,21)
    assert Q(bonds[3] + bonds[7], len(donor)) == Q(1,7) + shift
    if not changed:
        assert j == G["terminal_transfer"]()
    if not changed or copies == 2:
        singles, double, triple, residual = G["principal_minors"](bonds)
        assert singles == [j[i][i] for i in range(3)] and triple == Q(1,21)
        assert double == [Q(1,7)+shift, Q(5,21)-shift, Q(1,7)]
        assert residual == changed * Q(19,27783)
        print("  Donor 33, Gram residual", residual)
    else:
        assert Q(bonds[5] + bonds[7], len(donor)) > j[0][0]*j[2][2]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panel, marked = census()
    obstruction(panel, marked)
    reference = sample(panel, marked, SKY/"continuous/books.json.gz", 864, 1, False)
    check(panel, reference, reference, False)
    for archive, length, copies in [("fixed", 3456, 2), ("active", 5400, 1)]:
        data = sample(panel, marked, SKY/f"boundary_capacity/{archive}-books.json.gz",
                      length, copies, True)
        check(panel, data, reference, True)

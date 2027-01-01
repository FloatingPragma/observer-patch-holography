"""Replay all payments and test the distribution seen by all exterior readers."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "body.py"))
J = B["J"]
R = J["R"]
Q = J["Q"]
DIGEST = "fa1745351a2cf67b8cdd6470c17ace76c593e2f450eb6ef171886df0c68e4b51"
MODES = tuple("".join(x) for x in product("01", repeat=3))


def replay(lab, saved):
    products = R["audit"](lab)
    root = lab["root"]
    assert lab["mount"] == saved["mount"]
    cells = lab["cells"]
    chart = {int(u): v for u, v in lab["chart"].items()}
    parent = {int(u): v for u, v in lab["parent"].items()}
    private = [{str(c[k]) for k in R["D"]["template"]()} for c in cells]
    exterior = sorted(set(lab["chart"]).difference(*private))
    assert len(set.union(*private)) == 39 and str(root) in exterior
    prefix_counts = {str(u): 0 for u in chart}
    for cell in cells:
        for k in ("eu", "e0", "e1", "u", "r0", "r1", "cu", "c0", "c1"):
            prefix_counts[str(cell[k])] = 2 if k.startswith("e") else 1
    assert sum(prefix_counts.values()) == 36
    trials = saved["trials"]
    first, external, decision = {}, {}, {}
    total = 0
    for name, config, flip in Q["programs"]():
        if flip:
            continue
        v, t = map(int, name[:2])
        ticket = (v, t)
        trace = trials[name[:2]]
        before = trace["before"]
        original = lab["records"][name + "0"]
        assert before == {k: original[k][: 2 * n] for k, n in prefix_counts.items()}
        a, b = (bytes.fromhex(before[str(cells[1][k])])[0] for k in ("u", "r0"))
        assert a % 8 >= 3 and b % 8 >= 3 and a // 8 in (3, 7) and b // 8 in (5, 7)
        different = int((a // 8 == 7) != (b // 8 == 7))
        assert different == (v >> 1) & 1
        decision[ticket] = different
        assert set(trace["runs"]) == set(MODES)
        for mode, books in trace["runs"].items():
            left, right, reverse = map(int, mode)
            swapped = different ^ reverse
            corrected = list(config)
            if swapped:
                x, y, z = corrected[1]
                corrected[1] = (x, z, y)
            # Replay outer delivery with the selected middle value. The actual
            # middle writing and order are checked by the original two-order audit.
            expected, _ = R["delivery"](
                chart, cells, parent, root, corrected, 0, (left, 1, right)
            )
            mixed = lab["records"][f"{v}{t}{swapped}{left + 2 + 4 * right}"]
            for k in private[1]:
                expected[k] = mixed[k]
            assert books == expected
            assert all(books[k].startswith(word) for k, word in before.items())
            total += sum(len(word) for word in books.values()) // 4
            local = bytes.fromhex(books[str(root)])
            assert [x % 8 >= 3 for x in local] == [True, True, False, True, False]
            value = R["observe"](local[:4])
            first[ticket, mode] = value
            external[ticket, mode] = tuple(books[k] for k in exterior)
            assert value == B["sign"](t) * (-1) ** (
                left * (v & 1) + right * (v >> 2) + ((v >> 2) if swapped else different)
            )
    assert len(first) == 64 * 8
    return products, first, external, decision, total


def audit(lab, saved, pools):
    products, first, external, decision, total = replay(lab, saved)
    B["clock"](products, pools)
    old = {j: B["image"]([products[v, 0, 0][j] for v in B["V"]]) for j in range(8)}
    new = {j: B["image"]([first[(v, 0), j] for v in B["V"]]) for j in MODES}
    B["geometry"](old, new)
    joint = {}
    counts = {}
    switch = {}
    for key, pool in pools.items():
        other = J["SRC"]["opposite"](pool)
        switch[key] = F(sum(decision[t] for t in pool), len(pool))
        if key in ("slow0", "slow1"):
            assert sum(products[v, x, 0][0] > 0 for v, x in pool) == 8
            assert sum(first[t, "011"] > 0 for t in pool) == (
                12 if key == "slow0" else 4
            )
        for mode in MODES:
            seen = Counter(external[t, mode] for p in (pool, other) for t in p)
            dist = {rec: F(n, seen.total()) for rec, n in seen.items()}
            assert dist == joint.setdefault(mode, dist)
            assert len(dist) == 8 and set(dist.values()) == {F(1, 8)}
            for sign, sub in ((1, pool), (-1, other)):
                mean = F(sum(first[t, mode] for t in sub), len(sub))
                if key in B["STATES"]:
                    assert mean == sign * F(B["dot"](new[mode], B["STATES"][key]), 8)
                if mode == "010" and sign == 1:
                    counts[key] = sum(first[t, mode] > 0 for t in sub)
    assert [counts[k] for k in B["STATES"]] == [28, 16, 4, 16, 4, 56, 8, 16]
    assert len({switch[k] for k in B["POLES"]}) > 1
    probe = [
        (v, x)
        for v in (1, 2, 5, 6)
        for x in range(8)
        if B["sign"](x) == (-1 if v in (1, 5) else 1)
    ]
    assert [
        sum(products[v, t, 0][j] > 0 for v, t in probe) for j in (0, 1, 2, 3, 5, 6)
    ] == [8, 16, 0, 8, 8, 8]
    for mode in MODES:
        assert F(sum(first[t, mode] for t in probe), len(probe)) == F(new[mode][1], 4)
    return total, counts, switch


def check():
    pools = J["pools"]()
    B["identity"](pools)
    B["limits"](pools)
    new = J["SRC"]["archive"](HERE / "books.json.gz", DIGEST)
    old = J["SRC"]["A"]["archive"]()
    assert len(new) == len(old) == 3
    total = 0
    for lab, saved in zip(old, new, strict=True):
        paid, counts, switch = audit(lab, saved, pools)
        total += paid
    return total, counts, switch


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())

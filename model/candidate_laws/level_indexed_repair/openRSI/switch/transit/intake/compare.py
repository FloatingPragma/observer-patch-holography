"""Which observer can distinguish the clocks at 110? One price table per purchase."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOSE = run_path(str(HERE / "read.py"))
R = CLOSE["R"]
S = R["H"]["P"]["L"]["S"]
add = CLOSE["add"]
step = CLOSE["ROUND"]
z = add(CLOSE["OTHER"], step, -1)
mix = add({(1, 4): 1, (4, 1): 1, (2, 11): 1, (11, 2): 1}, step, -2)
LOCAL = (110, 79, 83, 147)
BUYERS = (0, 5, 12, 14, 25, 27, 29, 31, 44, 46, 50, 71)


def extra(reference):
    """Reconstruct all twelve native purchases from the same opening."""
    raw = decompress((HERE / "all.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "d84328c36a58afff915c638785afb59e3a35c1809920f049f27cb71aa34cc4e4"
    )
    cases = json.loads(raw)
    assert set(map(int, cases)) == set(BUYERS)
    _, row = reference
    assert {int(k): v for k, v in row["collar"]["grants"].items()} == dict.fromkeys(
        BUYERS, 7
    )
    for buyer in BUYERS:
        record = cases[str(buyer)]
        roster = {int(k): v for k, v in row["roster"].items()}
        start = row["start"].copy()
        for x, (doors, inputs, opening) in record["extra"].items():
            assert x not in start
            start[x] = opening
            roster[int(x)] = [doors, inputs]
        grants = dict.fromkeys(BUYERS, 7)
        grants[46] -= 1
        grants[14] += 1
        grants[buyer] += 1
        trial = dict(record, opening={k: start[k][2:] for k in record["words"]})
        tape = S["settle"](roster, row["sink"], trial, grants)
        assert len(tape) == 242 and trial["loss"] == 5
        words = {v: S["answer"](v, t, roster) for v, t in tape.items()}
        if words[110] == reference[0][110]:
            yield buyer, (words, row | {"start": start})


def register(panel):
    words, row = panel
    pred = R["H"]["graph"](words, row["sink"])
    succ = defaultdict(list)
    for item, prior in pred.items():
        for p in prior:
            succ[p].append(item)
    resident = {int(v) for v, x in row["start"].items() if x[2] == 1}
    assert len(resident) == 162
    receipt = {}
    for v in resident:
        credit = row["start"][str(v)][0]
        for j, (inc, _) in enumerate(words[v]):
            if inc:
                credit += 1
                if j + 1 == len(words[v]) or not words[v][j + 1][0]:
                    receipt[v, credit] = (v, j)
    edges = list(CLOSE["payments"](words, succ, resident))
    return pred, succ, receipt, edges


def local(panel, reference, pred, succ, receipt):
    """Both the immediate books and the causal interval match exactly."""
    w, row = panel
    for v in LOCAL:
        assert w[v] == reference[0][v]
        for k in ("roster", "start"):
            assert row[k][str(v)] == reference[1][k][str(v)]
    assert [len(w[v]) for v in LOCAL] == [40, 56, 32, 22]
    x, y = receipt[110, 28], receipt[110, 29]
    assert (x, y) == ((110, 32), (110, 34))
    middle = R["reached"](pred, y) & R["reached"](succ, x)
    assert middle == {(110, j) for j in range(32, 35)} | {
        (147, j) for j in range(16, 20)
    }
    assert w[110][32:35] == ((1, 79), (0, 147), (1, 147))
    assert w[147][16:20] == ((1, 110), (0, 188), (1, 184), (0, 110))
    # The comparison from 52 is available upstream of 110's receipt 26.
    assert (52, 55) in pred[79, 40] and (79, 43) in pred[receipt[110, 26]]
    assert w[52][55] == (0, 79)
    return (
        int((1, 35) in (w[52][13], w[52][52])),
        w[52][53][0],
        int(w[52][18] == (1, 35)),
    )


def compare(panel, label, reference):
    pred, succ, rc, edges = register(panel)
    basis = {}
    path, root = CLOSE["forest"](edges, basis)

    def zero(row):
        return not CLOSE["reduce_row"](row, basis)

    def gap(v, p, q):
        a, b = rc[v, p], rc[v, q]
        assert root[a] == root[b]
        return add(path[b], path[a], -1)

    def test(v, p, q, n, delta=None):
        effect = add(gap(v, p, q), step, -n)
        assert zero(add(effect, delta or {}, -1)), (v, p, q, n)

    test(110, 21, 22, 1)
    # Keep experimental feasibility distinct from proving the implications.
    if label in ("A", "B"):
        CLOSE["fit"](pred, succ, edges, path, root)
    else:
        CLOSE["fit"](pred, succ, edges, path, root, signs=(0,))
    if label in ("A", "B", "0", "5", "14"):
        actual = local(panel, reference, pred, succ, rc)
        expected = {
            "A": (1, 0, 0),
            "0": (1, 1, 0),
            "5": (0, 1, 0),
            "14": (0, 0, 0),
            "B": (1, 1, 1),
        }
        assert actual == expected[label]
        n = {"A": 39, "B": 36, "0": 27, "5": 28, "14": 31}[label]
        test(110, 28, 29, n, mix if label == "B" else {})
        test(110, 29, 30, 1, z)
        assert zero(z) == (label in ("5", "14"))
        if label == "B":
            test(3, 161, 162, 1, add({}, mix, -1))
            test(1, 25, 26, 0, {(1, 4): 1, (4, 1): 1})
            test(2, 32, 33, 0, {(2, 11): 1, (11, 2): 1})
            assert not zero(mix) and not zero(z)
            CLOSE["fit"](
                pred, succ, edges, path, root, {(2, 11): 1, (41, 22): -1, (43, 24): -1}
            )
        print(label, len(pred), len(basis), actual, n, "+ S/R" if label == "B" else "")
    if label in ("0", "5", "14"):
        return
    if label == "original B":
        assert zero(mix)
        for a, b in ((1, 4), (2, 11)):
            assert not zero(add({(a, b): 1, (b, a): 1}, step, -1))
    counts = Counter()
    for v in (0, 5):
        marks = sorted(k for u, k in rc if u == v)
        for a, b in pairwise(marks):
            d = gap(v, a, b)
            n, r = divmod(sum(d.values()), 2)
            assert n > 0 and not r
            part = "fixed"
            if label in ("A", "B") and (v, a, b, n) in (
                (0, 231, 232, 20),
                (5, 257, 258, 30) if label == "A" else (5, 256, 257, 30),
            ):
                part = "via 83"
            if label == "B" and (v, a, b, n) in ((0, 229, 230, 8), (5, 253, 254, 11)):
                part = "via 1 and 2"
            off = {"fixed": {}, "via 83": z, "via 1 and 2": mix}[part]
            test(v, a, b, n, off)
            assert zero(off) == (part == "fixed")
            counts[part] += 1
    return counts


def main():
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert (
            sha256((R["LOOPS"] / (name + ".json.gz")).read_bytes()).hexdigest()
            == digest
        )
    panels = list(R["H"]["panels"]())
    ref = panels[2]
    assert len(panels) == 8
    counts = Counter()
    for i, panel in enumerate(panels):
        counts.update(
            compare(panel, ("original A", "original B", "A", "B")[i % 4], ref)
        )
    assert counts == {"fixed": 814, "via 83": 8, "via 1 and 2": 4}
    print("Independent purchases", counts)
    follow = dict(extra(ref))
    assert sorted(follow) == [0, 5, 14]
    for v, panel in follow.items():
        compare(panel, str(v), ref)
    print("All 12 one-unit changes checked. Three preserve 110 and its neighbours.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()

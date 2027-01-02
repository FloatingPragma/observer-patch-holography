"""Identify the remaining q97 round under a stated extension of delay transfer."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOOPS = HERE.parents[1]
CUT = run_path(str(HERE.parents[4] / "openRSI/switch/transit/intake/read.py"))
H = CUT["R"]["H"]
SOURCE = run_path(str(LOOPS / "source.py"))
DELTA = CUT["add"](CUT["OTHER"], CUT["ROUND"], -1)


def decode(row, case, label, priority):
    chart = {int(k): v for k, v in row["roster"].items()}
    start = {int(k): v for k, v in row["start"].items()}
    for key, (doors, peers, initial) in case["extra"].items():
        chart[int(key)] = [doors, peers]
        start[int(key)] = initial
    if priority:
        chart[27] = [chart[27][0], chart[27][1][::-1]]
    if label.startswith("to") or "-" in label or label == "split":
        grants = {int(k): v for k, v in row["collar"]["grants"].items()}
        if label == "split":
            moves = [(44, 5), (44, 14)]
        elif "-" in label:
            moves = [tuple(map(int, label.split("-")))]
        else:
            moves = [(44, int(label[2:]))]
        for x, y in moves:
            grants[x] -= 1
            grants[y] += 1
        assert len(grants) == 12 and sum(grants.values()) == 84
    else:
        grants = dict(zip((79, 83, 147), map(int, label), strict=True))
    out, loss, _ = SOURCE["continue_opening"](
        chart, row["sink"], {u: a[2:] for u, a in start.items()}, grants)
    assert case["words"] == {str(u): w.hex() for u, w in out.items()}
    assert loss == case["loss"]
    words = {u: SOURCE["answer"](u, w, chart) for u, w in out.items()}
    for x, y in ((110, 83), (83, 110)):
        k, sent = start[x][0], []
        for inc, other in words[x]:
            k += inc
            if not inc and other == y:
                sent.append(k)
        peers = [v for inc, v in words[y] if inc]
        assert [t for v, t in zip(peers, case["front"][str(y)], strict=True) if v == x] == sent
    return words, start


def links(words, start, sink):
    pred = H["graph"](words, sink)
    succ = defaultdict(list)
    for x, earlier in pred.items():
        for p in earlier:
            succ[p].append(x)
    resident = {v for v, s in start.items() if s[2] == 1}
    edges = list(CUT["payments"](words, succ, resident))
    return pred, succ, edges


def experiment(row, case, label, priority, base):
    words, start = decode(row, case, label, priority)
    pred, succ, edges = links(words, start, row["sink"])
    path, root = CUT["forest"](edges, {})
    CUT["fit"](pred, succ, edges, path, root, signs=(0,))
    if label.startswith("to"):
        # Test each purchase alone as an extension, never pooling winners.
        pivots = base.copy()
        CUT["forest"](edges, pivots)
        assert len(pivots) == 211 and not CUT["reduce_row"](DELTA, pivots)
        return
    credit = {}
    for u, word in words.items():
        t = start[u][0]
        for j, (inc, _) in enumerate(word):
            t += inc
            credit[u, j] = u, t
    arrows = {(credit[v], credit[w]) for v, w in edges}
    a = (110, 14)
    b = (79, 19 + int(label[0]))
    c = (83, 13 + int(label[1]))
    end = (110, 15 if label == "211" else 16)
    assert (a, b) in arrows and (b, end) in arrows and (a, c) in arrows
    assert ((c, end) in arrows) == (label != "211")
    if label != "211":
        local = {}
        CUT["forest"](edges, local)
        eq = CUT["add"](CUT["OTHER"], {(110, 79): 1, (79, 110): 1}, -1)
        assert not CUT["reduce_row"](eq, local)


def main():
    pivots, records = {}, []
    for i, panel in enumerate(H["panels"]()):
        gaps, _, _ = CUT["read"](panel, i % 4, pivots)
        records.extend(gaps)
    assert len(pivots) == 210 and len(records) == 826
    assert CUT["reduce_row"](DELTA, pivots)
    through = CUT["add"]({(110, 79): 1, (79, 110): 1}, CUT["ROUND"], -1)
    assert not CUT["reduce_row"](through, pivots)
    solved = pivots.copy()
    CUT["reduce_row"](DELTA, solved, True)
    pending = Counter()
    for trial, v, a, b, n, residual in records:
        if CUT["reduce_row"](residual, pivots):
            pending[v, a, b, n] += 1
        assert not CUT["reduce_row"](residual, solved)
    assert pending == {(0, 231, 232, 20): 4, (5, 257, 258, 30): 2, (5, 256, 257, 30): 2}
    source = json.loads(decompress((LOOPS / "source.json.gz").read_bytes()))
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "6f173530dacd2b0e70e426fdfd7174cd7f8e705c8aa754e88503b5288b35067b"
    data = json.loads(raw)
    assert len(data) == 2
    for priority, trials in enumerate(data):
        assert set(trials) == {SOURCE["A"], SOURCE["B"]}
        for name, purchases in trials.items():
            targets = {"to0"} if name == SOURCE["A"] else {"to5", "to14"}
            assert set(purchases) == targets | {"221", "331", "211"}
            for label, case in purchases.items():
                experiment(source[name], case, label, priority, pivots)
    print("Two short paths agree. Each fixed-budget challenge separately fixes the contrast.")
    print("826 of 826 gaps in round units under the extended delay assumption.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

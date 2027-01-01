"""A three-gap test for all nonnegative sums of delivered receipt increments."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parent / "readings.py"))
TEST = PREV["TEST"]
R = TEST["R"]
CLOSE = TEST["CLOSE"]
add = CLOSE["add"]
SMALL = {7, 16, 29, 33, 48, 52, 54, 75, 79, 81, 108, 110}
TIMES = (15, 16, 21, 22, 30, 31)


def relay(words, records):
    """Join the three registrations on each sender's outgoing ordinal to 110."""
    mail = defaultdict(deque)
    for sender in (79, 83, 147):
        trace = records[f"108-{sender}"][str(sender)]
        pos = 0
        for inc, v in words[sender]:
            if inc:
                pos += 1
            elif v == 110:
                assert pos > 0
                mail[sender].append(trace[pos - 1])
        assert pos == len(trace)
    value = 15
    marks = []
    for inc, u in words[110]:
        if inc:
            value = max(value, mail[u].popleft())
            marks.append(value)
    assert not any(mail.values())
    return marks


def census(panel, record, earlier, pred, rc):
    words, row = panel
    assert [row["start"][str(v)][0] for v in (75, 79, 108, 110)] == [40, 19, 15, 11]
    traces = {
        75: earlier["front"]["110"],
        79: record["110-79"]["110"],
        108: relay(words, record),
    }
    past = {k: R["reached"](pred, rc[110, k]) for k in TIMES}
    marks = {v: tuple(t[k - 12] for k in TIMES) for v, t in traces.items()}
    assert marks == {
        75: (45, 49, 70, 70, 93, 93),
        79: (23, 26, 32, 35, 45, 47),
        108: (16, 19, 27, 27, 39, 40),
    }
    for v, counts in marks.items():
        initial = row["start"][str(v)][0]
        for k, t in zip(TIMES, counts, strict=True):
            assert t > initial
            assert t == initial + sum(words[u][j][0] for u, j in past[k] if u == v)
    # No first appearance of any other sender can bring in even an old mark.
    extension = {(79, i) for i in range(52, 56)} | {
        (108, 48),
        (108, 49),
        (110, 37),
        (110, 38),
    }
    assert past[31] - past[30] == extension
    assert all((u, 0) in past[30] for u, _ in extension)
    moves = []
    for p, q in ((15, 16), (21, 22), (30, 31)):
        assert past[p] < past[q]
        moves.append(Counter(v for v, j in past[q] - past[p] if words[v][j][0]))
    assert moves[2] == {110: 1, 79: 2, 108: 1}
    assert {u: tuple(a[u] for a in moves) for u in (110, 79, 108, 75)} == {
        110: (1, 1, 1),
        79: (3, 3, 2),
        108: (3, 0, 1),
        75: (4, 0, 0),
    }
    for u in words:
        x, d, y = (a[u] for a in moves)
        assert x + 2 * d >= 3 * y
        if u != 108:
            assert d >= y


def paths(label, rows, rc, edges):
    """No transferred link prices. Check a signed identity on twelve readers."""
    net = Counter()
    links = Counter()
    used = set(edges)
    for w, u, j, v, k in rows:
        assert u in SMALL and v in SMALL and (rc[u, j], rc[v, k]) in used
        net[u, j] -= w
        net[v, k] += w
        links[u, v] += w
    assert not any(links.values())
    assert net == Counter(
        {
            (110, 15): -1,
            (110, 16): 1,
            (110, 21): -3,
            (110, 22): 3,
            (110, 30): 3,
            (110, 31): -3,
        }
    )
    assert sum(abs(t[0]) for t in rows) == (176 if label == "0" else 170)
    # On A, dropping any one reader prevents this same linear implication.
    if label == "A":
        for omitted in SMALL:
            keep = SMALL - {omitted}
            basis = {}
            path, root = CLOSE["forest"](
                [(u, v) for u, v in edges if u[0] in keep and v[0] in keep], basis
            )
            if any(rc[p] not in path for p in net if net[p]):
                continue
            sums = Counter()
            form = {}
            for k, t in net.items():
                if t:
                    sums[root[rc[k]]] += t
                    form = add(form, path[rc[k]], t)
            assert any(sums.values()) or CLOSE["reduce_row"](form, basis)
    # Verify both individual multiples on the slightly larger set.
    for keep, ok in ((SMALL, False), (SMALL | {112, 145}, True)):
        basis = {}
        path, root = CLOSE["forest"](
            [(u, v) for u, v in edges if u[0] in keep and v[0] in keep], basis
        )

        def gap(k):
            a, b = rc[110, k], rc[110, k + 1]
            assert root[a] == root[b]
            return add(path[b], path[a], -1)

        for k, factor in ((15, 3), (30, 2)):
            residual = add(gap(k), gap(21), -factor)
            assert (not CLOSE["reduce_row"](residual, basis)) == ok


def controls():
    # Triples are X,D,Z, in D units. All arithmetic is exact.
    target = (3, 1, 2)

    def error(own, via108, via75):
        values = (own + 3 * via108 + 4 * via75, own, own + via108)
        return max(abs(x / y - 1) for x, y in zip(values, target, strict=True))

    assert error(F(12, 11), F(8, 11), 0) == F(1, 11)
    assert error(F(4, 3), 0, F(1, 6)) == F(1, 3)
    assert error(F(3, 2), 0, 0) == F(1, 2)
    # A varying price per active tick. The long interval is outside this fit.
    assert (1 + 3 * F(2, 3), 1, F(6, 5) + F(4, 5)) == target
    assert (2 + 4 * F(1, 4), 1, 2) == target


def main():
    priors = list(R["H"]["panels"]())
    old = {"A": priors[2], "B": priors[3]}
    old.update({str(v): p for v, p in TEST["extra"](old["A"])})
    previous = PREV["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    records = PREV["archive"](
        "three/marks",
        "07fa795f2af4e64015cf7911d7bce11a3dd2203e910a39584b396f6227c757e2",
    )
    sums = json.loads(decompress((HERE / "paths.json.gz").read_bytes()))
    assert set(records) == {"0", "1"} and set(sums) == set(old)
    for mode, instruments in records.items():
        for key, ref in old.items():
            prior = previous[mode][key]
            panel = PREV["panel"](prior, ref, mode == "1", key)
            pred, _, rc, edges = TEST["register"](panel)
            census(
                panel,
                {name: t[key] for name, t in instruments.items()},
                prior,
                pred,
                rc,
            )
            paths(key, sums[key], rc, edges)
        print("Priority", mode, "all five three-gap comparisons pass.")
    controls()
    print("Sharp errors: 1/11, 1/3, 1/2. Minimum spread: 6/5.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()

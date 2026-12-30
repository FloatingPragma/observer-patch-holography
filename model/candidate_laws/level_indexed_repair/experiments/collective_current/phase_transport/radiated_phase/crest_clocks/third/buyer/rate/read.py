"""Infer affine clock rates from every cross-clock precedence in the paid panel."""

from collections import Counter, deque
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
THREE = HERE.parents[1]
GRAPH = run_path(str(THREE.parents[1] / "chronology/read.py"))
FAR, F_PAYER, WITNESS, W_PAYER = 62737, 63112, 62725, 63106


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def snapshot(gap, rev, archive, short, buyer):
    key = f"52/4/{rev}/1/"
    if gap == 2:
        light, dark = (short[f"{rev}/{k}"] for k in ("three", "blank"))
    else:
        light, dark = (archive["scans"][key + k] for k in ("three", "blank"))
    for u in (WITNESS, W_PAYER):
        assert light[str(u)] == dark[str(u)]
    work = buyer[f"52/{gap}/{rev}/three"]
    for u, raw in work["before"].items():
        assert light[u].startswith(raw + work["branches"]["free"]["contacts"][u])
    panel = {
        int(u): dict(issues=d, payers=q, book=light[u])
        for u, (d, q) in archive["chart"].items()
    }
    ancestors, descendants, _, closings, _ = GRAPH["build"](panel)

    def ticks(u, p):
        opcode = 3 + panel[u]["payers"].index(p)
        return [
            (u, k)
            for k, w in enumerate(bytes.fromhex(light[str(u)]))
            if w % 8 == opcode
        ]

    ft = ticks(FAR, F_PAYER)
    wt = ticks(WITNESS, W_PAYER)

    def relations(event):
        past = GRAPH["reachable"](ancestors, event)
        future = GRAPH["reachable"](descendants, event)

        def span(beats):
            lo = [i for i, v in enumerate(beats, 1) if v in past and v != event]
            hi = [i for i, v in enumerate(beats, 1) if v in future and v != event]
            return max(lo, default=None), min(hi, default=None)

        return span(ft), span(wt)

    limits = [(i, *relations(event)[1]) for i, event in enumerate(ft, 1)]
    selected = []
    confirmations = []
    raw = bytes.fromhex(light[str(FAR)])
    assert len(ft) == len(wt) == 18
    for i in (8, 8 + gap):
        pos, amplitude = closings[FAR][i - 1]
        assert amplitude == 1 and ft[i - 1] == (FAR, pos - 1)
        assert [panel[FAR]["payers"][w % 8 - 3] for w in raw[pos - 3 : pos]] == [
            62742,
            62832,
            F_PAYER,
        ]
        assert all(w % 8 >= 3 for w in raw[pos - 3 : pos]) and raw[pos] % 8 < 3
        selected.append(relations((FAR, pos)))
        confirmations.append((FAR, pos))
    return limits, selected, ft, wt, confirmations, descendants


def rate(limits):
    lower = [(k, lo) for k, lo, _ in limits if lo is not None]
    upper = [(k, hi) for k, _, hi in limits if hi is not None]
    floor = Q(0)
    ceiling = None
    for i, s in lower:
        for j, e in upper:
            if i == j:
                assert s < e
            elif i > j:
                floor = max(floor, Q(s - e, i - j))
            else:
                bound = Q(e - s, j - i)
                ceiling = bound if ceiling is None else min(bound, ceiling)
    assert ceiling and floor < ceiling
    return floor, ceiling


def extension(graph, anchors):
    """Each clock/confirmation anchor strictly follows every earlier anchor."""
    indegree = Counter()
    for u, row in graph.items():
        indegree[u] += 0
        indegree.update(row)
    pending = deque(k for k, v in indegree.items() if not v)
    earliest = {}
    visited = 0
    while pending:
        u = pending.popleft()
        visited += 1
        past = earliest.get(u)
        if u in anchors:
            assert past is None or anchors[u] > past
            past = anchors[u]
        for v in graph.get(u, ()):
            if past is not None:
                earliest[v] = max(earliest.get(v, past), past)
            indegree[v] -= 1
            if not indegree[v]:
                pending.append(v)
    assert visited == len(indegree) and set(anchors) <= set(indegree)


def run():
    archive = load(THREE / "clocks.json.gz")
    short = load(HERE / "short.json.gz")
    buyer = load(HERE.parent / "books.json.gz")
    for rev in (0, 1):
        for u in (WITNESS, W_PAYER):
            books = {
                source[str(u)]
                for label in ("three", "blank")
                for source in (
                    short[f"{rev}/{label}"],
                    archive["scans"][f"52/4/{rev}/1/{label}"],
                )
            }
            assert len(books) == 1 and len(bytes.fromhex(books.pop())) == 108
        rates = {}
        for gap in (2, 4):
            limits, spans, ft, wt, confirm, graph = snapshot(
                gap, rev, archive, short, buyer
            )
            rates[gap] = rate(limits)
            assert rates[gap] == (Q(14, 17), Q(11, 8))
            assert (18, 16, None) in limits and (1, None, 2) in limits
            assert (6, 4, 7) in limits and (14, 11, 15) in limits
            assert spans == [((8, 9), (6, 9)), ((8 + gap, 9 + gap), (6 + gap, 9 + gap))]
            offset, period, times = (
                (Q(-5, 2), Q(6, 5), (Q(15, 2), Q(21, 2)))
                if gap == 2
                else (Q(0), Q(9, 10), (Q(8), Q(11)))
            )
            anchors = {v: Q(j) for j, v in enumerate(wt, 1)}
            anchors.update({v: offset + j * period for j, v in enumerate(ft, 1)})
            anchors.update(dict(zip(confirm, times, strict=True)))
            extension(graph, anchors)
            assert times[1] - times[0] == 3
        short_lo, short_hi = rates[2]
        long_lo, long_hi = rates[4]
        low, high = 2 * long_lo / short_hi, 2 * long_hi / short_lo
        assert (low, high) == (Q(224, 187), Q(187, 56))
        assert (low - 1) / (low + 1) == Q(37, 411)
    print("Two work settings and both windows: 14/17 < far / witness period < 11/8.")
    print("Incoming crest intervals: 224/187 < long / short < 187/56.")
    print("Inverse-gap work calibration has worst relative error > 37/411;")
    print("both later crest confirmation gaps can equal 3 witness periods.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()

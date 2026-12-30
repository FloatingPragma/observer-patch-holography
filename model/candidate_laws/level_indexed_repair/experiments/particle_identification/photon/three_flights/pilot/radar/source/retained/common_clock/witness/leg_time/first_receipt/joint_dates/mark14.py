"""Sharp phase bounds for the enrolled fourteenth receipts, with optional clock standards."""

from pathlib import Path
from runpy import run_path
from math import inf
import sys

A, B, C = 417, 160, 1950
KEYS = ("-1/4/1/1603", "-1/4/2/189")


def extremal(sequence, pred, clocks, mode):
    # Anchor just A14 and B14, or some of the 36 ordinal marks per observer.
    # Date of each anchor = the station's unknown origin + its known offset.
    anchors = {}
    for u, stamps in clocks.items():
        if u in (A, B) and mode in ("order", "outside"):
            anchors[u, stamps[13]] = (u, 0)
        elif (
            mode == "all"
            or (u in (A, B) and mode in ("pair", "three"))
            or (u == C and mode in ("outside", "three"))
        ):
            for n, i in enumerate(stamps, 1):
                anchors[u, i] = u, n
    nodes = {u for u, n in anchors.values()}
    best = {}
    witness = {}
    history = {}
    for e in sequence:
        past = {}
        for p in pred[e]:
            for u, n in history[p].items():
                past[u] = max(n, past.get(u, -1))
        if e in anchors:
            v, j = anchors[e]
            for u, i in past.items():
                if u != v and i - j > best.get((u, v), -inf):
                    best[u, v] = i - j
                    witness[u, v] = i, j
            past[v] = j
        history[e] = past
    # A path Ui < Vj forces origin(V)-origin(U) > i-j. Strict
    # inequalities are feasible precisely when every cycle is negative.
    edges = {(u, v): best.get((u, v), -inf) for u in nodes for v in nodes}
    for k in nodes:
        for u in nodes:
            for v in nodes:
                edges[u, v] = max(edges[u, v], edges[u, k] + edges[k, v])
    assert all(edges[u, u] < 0 for u in nodes)
    return (edges[A, B], -edges[B, A]), best, witness


def check(guide):
    g = run_path(str(guide))
    result = {}
    for key, seq, pred, clocks, legs in g["archive"]():
        if key not in KEYS:
            continue
        path = {issue[0] for issue, receipt, interval in legs}
        for u, payer in ((A, 422), (B, 1601), (C, 1945)):
            assert set(g["RELAY"]["P"]["peers"](u)) - path == {payer}
            assert len(clocks[u]) == 36
        intervals = {}
        for mode in ("order", "pair", "outside", "three", "all"):
            intervals[mode], edges, witness = extremal(seq, pred, clocks, mode)
            if mode == "all":
                if key == KEYS[0]:
                    assert (
                        witness[A, B] == (14, 14)
                        and witness[B, C] == (14, 25)
                        and witness[C, A] == (2, 14)
                    )
                else:
                    assert (
                        witness[A, B] == (13, 14)
                        and witness[B, C] == (14, 26)
                        and witness[C, A] == (2, 13)
                    )
        assert intervals["three"] == intervals["all"]
        print(key, intervals, flush=True)
        result[key] = intervals
    assert result[KEYS[0]] == dict(
        order=(0, inf), pair=(0, inf), outside=(0, 23), three=(0, 23), all=(0, 23)
    )
    assert result[KEYS[1]]["order"] == (-inf, inf) and result[KEYS[1]]["pair"] == (
        -1,
        inf,
    )
    assert result[KEYS[1]]["outside"] == (-inf, 24)
    assert result[KEYS[1]]["all"] == (-1, 23)
    lo1, hi1 = result[KEYS[0]]["all"]
    lo2, hi2 = result[KEYS[1]]["all"]
    assert (lo2 - hi1, hi2 - lo1) == (-24, 23)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Use assertions and optionally the path to guide.py.")
    check(
        Path(sys.argv[1]).resolve()
        if len(sys.argv) == 2
        else Path(__file__).resolve().with_name("guide.py")
    )

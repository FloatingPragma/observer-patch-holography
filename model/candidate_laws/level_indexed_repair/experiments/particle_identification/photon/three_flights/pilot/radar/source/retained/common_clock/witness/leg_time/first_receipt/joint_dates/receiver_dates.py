"""Date every payment with two named incoming pilots and check all possible affine ratios."""

from collections import defaultdict, deque
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

R, F, V, G = 62742, 62737, 1950, 1945


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def match(raw, guide, *, scale=None, start=None):
    """Stream the local and bilateral order, retaining both last causal pilot ordinals."""
    books = {int(h): bytes.fromhex(w) for h, w in raw.items()}
    chart = {
        h: tuple(guide["peers"](h)) + tuple(-v for v in guide["inputs"](h, False))
        for h in books
    }
    total = sum(map(len, books.values()))
    scale = scale or (total + 1)
    initial_r, initial_v, previous_dates = start or (0, 0, {})
    index = dict.fromkeys(books, 0)
    history = {u: (0, 0, previous_dates.get(u, 0)) for u in books}
    pending = deque(books)
    scheduled = set(books)
    lanes = defaultdict(deque)
    n_r, n_v, count = initial_r, initial_v, 0
    # For positive periods keep only the tightest inequality at each ordinal.
    lower, upper = {}, {}
    while pending:
        u = pending.popleft()
        scheduled.remove(u)
        i, book = index[u], books[u]
        r, v, last = history[u]
        while i < len(book):
            word = book[i]
            peer = chart[u][word % 8]
            if peer < 0:
                sent = lanes[-peer, u]
                if not sent:
                    break
                tag, prev_r, prev_v, issued = sent.popleft()
                assert tag == word // 8
                r, v = max(r, prev_r), max(v, prev_v)
                earliest = max(last, issued) + 1
                if (u, -peer) == (R, F):
                    n_r += 1
                    r = n_r
                    last = 2 * r * scale
                    if v:
                        lower[v] = min(lower.get(v, r), r)
                elif (u, -peer) == (V, G):
                    n_v += 1
                    v = n_v
                    last = v * scale
                    if r:
                        upper[r] = min(upper.get(r, v), v)
                else:
                    last = earliest
                assert last >= earliest
            else:
                last += 1
                lanes[u, peer].append((word // 8, r, v, last))
                if peer not in scheduled and index[peer] < len(books[peer]):
                    pending.append(peer)
                    scheduled.add(peer)
            count += 1
            i += 1
        index[u] = i
        history[u] = r, v, last
    assert count == total and not any(lanes.values())
    return n_r, n_v, total, lower, upper, {u: h[2] for u, h in history.items()}


def exposures(ruler):
    feedback = ruler / "feedback"
    source = load(feedback / "source/source.json.gz")
    for key, case in source.items():
        yield "source/" + key, case["pages"]
    for archive in ("reports", "long"):
        for key, raw in load(ruler / (archive + ".json.gz")).items():
            yield archive + "/" + key, raw
    # The native replies.py normalizes each exposure to one common baseline by
    # removing only the reply entries at these four named stations.
    ordinary = source["0/vacant"]["pages"]
    for key, patch in load(feedback / "marks.json.gz").items():
        assert set(patch) == {"1945", "1947", "1949", "1950"}
        yield "replies/" + key, ordinary | patch


def check(ruler, radar):
    guide = run_path(str(radar))
    lower, upper = {}, {}
    completed = {}
    for key, raw in exposures(ruler):
        nr, nv, size, lb, ub, _ = match(raw, guide)
        completed[key] = nr, nv, size
        for v, r in lb.items():
            lower[v] = min(lower.get(v, r), r)
        for r, v in ub.items():
            upper[r] = min(upper.get(r, v), v)
        if key == "replies/437/637":
            assert lb[637] == 593 and ub[1] == 186
        if key == "source/0/vacant":
            assert lb[370] == 459
        if key == "long/0":
            assert ub[2049] == 4282
    assert len(completed) == 21
    assert completed["source/0/vacant"] == (645, 1494, 1465734)
    assert completed["long/0"] == (2053, 4310, 219780)
    # A shared phase d requires j - pi < d < k - pl for all Vj < Ri and Rl < Vk.
    # Eliminate d using exact integer pairs. Every relation between two anchors
    # is present; strict compatible anchor dates extend to this finite DAG.
    min_p, max_p = Q(0), None
    for v_before, r_after in lower.items():
        for r_before, v_after in upper.items():
            if r_before < r_after:
                min_p = max(min_p, Q(v_after - v_before, r_before - r_after))
            elif r_before > r_after:
                new = Q(v_after - v_before, r_before - r_after)
                max_p = new if max_p is None else min(max_p, new)
            else:
                assert v_before < v_after
    assert (min_p, max_p) == (Q(451, 592), Q(652, 265))
    phase = (
        max(v - 2 * r for v, r in lower.items()),
        min(v - 2 * r for r, v in upper.items()),
    )
    assert phase == (-548, 184)
    print(
        f"{len(completed)} complete books dated with R:F period 2, 1950:1945 period 1, offset zero."
    )
    print(
        f"Common admissible ratios ({min_p}, {max_p}); at 2, offsets {phase} in 1950 periods."
    )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) not in (1, 3):
        raise SystemExit(
            "Enable assertions. Optional arguments are the ruler directory and radar/read.py."
        )
    here = Path(__file__).resolve().parent
    ruler, radar = (
        map(Path, sys.argv[1:])
        if len(sys.argv) == 3
        else (
            here.parent / "ruler",
            next(p for p in here.parents if p.name == "radar") / "read.py",
        )
    )
    check(ruler, radar)

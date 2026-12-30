"""Join a strictly periodic dated block to the two recorded acknowledgements."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "receiver_dates.py"))
R, F, V, G = [M[k] for k in ("R", "F", "V", "G")]
SCALE = 10**7


def period(raw, radar, counts, before):
    log, pairs = radar["signed"](raw, False)
    edges = []
    zero = (-1, -1)
    nr, nv = counts
    pins = {}
    for u, words in log.items():
        edges.append((zero, (u, 0), before[u] + 1))
        for i, (sense, peer, _) in enumerate(words):
            e = u, i
            if i:
                edges.append(((u, i - 1), e, 1))
            if sense == "in":
                edges.append((pairs[e], e, 1))
                if (u, peer) == (R, F):
                    nr += 1
                    pins[e] = 2 * nr * SCALE
                elif (u, peer) == (V, G):
                    nv += 1
                    pins[e] = nv * SCALE
        edges.append(((u, len(words) - 1), (u, 0), 1 - 2 * SCALE))
    assert (nr, nv) == (counts[0] + 1, counts[1] + 2)
    for e, t in pins.items():
        edges.extend(((zero, e, t), (e, zero, -t)))
    # Longest required lower bounds from the absolute origin. Every clock date
    # is both a lower and upper bound. Positive cycles would reject assembly.
    x = {e: 0 for u, v, _ in edges for e in (u, v)}
    for _ in x:
        moved = False
        for u, v, d in edges:
            if x[u] + d > x[v]:
                x[v] = x[u] + d
                moved = True
        if not moved:
            break
    assert all(x[u] + d <= x[v] for u, v, d in edges)
    times = {e: t - x[zero] for e, t in x.items()}
    assert all(times[e] == t for e, t in pins.items())
    after = before.copy()
    for u, w in log.items():
        after[u] = times[u, len(w) - 1]
        assert before[u] < times[u, 0] and after[u] < times[u, 0] + 2 * SCALE
    return nr, nv, after


def check(ruler, radar_file, cut_path):
    import json

    g = run_path(str(radar_file))
    load = M["load"]
    src = load(ruler / "feedback/source/source.json.gz")["0/vacant"]["pages"]
    raw = src | load(ruler / "feedback/marks.json.gz")["437/637"]
    block = load(ruler / "feedback/period.json.gz")
    if cut_path.suffix == ".gz":
        cut = load(cut_path)
    else:
        cut = json.loads(cut_path.read_text())
    before = {}
    after = {}
    for u, w in raw.items():
        s = cut.get(u, 0) * 2
        b = block.get(u, "")
        assert w[s : s + len(b)] == b
        before[u], after[u] = w[:s], w[s + len(b) :]
    nr, nv, n1, _, _, early = M["match"](before, g, scale=SCALE)
    assert (nr, nv) == (250, 499)
    nr, nv, late = period(block, g, (nr, nv), early)
    fr, fv, n2, _, _, _ = M["match"](after, g, scale=SCALE, start=(nr, nv, late))
    assert (fr, fv) == (645, 1494)
    print(
        f"Prefix {n1} entries; one translatable 2,280-entry block; suffix {n2} entries. Exact 2:1, offset zero."
    )
    # Every extra block is translated in date by exactly two guide periods.
    # Quiet stations have no intervening contact; translating their suffix
    # can only increase the gap. Each complete section matches bilateral tickets.
    print(
        "Arbitrarily many finite copies of this block preserve all signed orders at this positive margin."
    )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) not in (1, 4):
        raise SystemExit(
            "Use assertions. Optional arguments: ruler directory, radar/read.py, and stored cut."
        )
    if len(sys.argv) == 1:
        ruler = HERE.parent / "ruler"
        radar = next(p for p in HERE.parents if p.name == "radar") / "read.py"
        cut = HERE / "cut250.json.gz"
    else:
        ruler, radar, cut = map(Path, sys.argv[1:])
    check(ruler, radar, cut)

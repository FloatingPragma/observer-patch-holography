"""Identify the two radar comparisons from the local books alone."""

from collections import Counter, defaultdict
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
G = run_path(str(R["SCAN"] / "speed/radar/guides.py"))
W, V, K, B, J = G["PILOT"]
X, C, U = R["X"], 32676879, 32670742
H, M = 32670723, 32670721


def load():
    return json.loads(gzip.decompress((HERE / "duo.json.gz").read_bytes()))


def inbound(page, u):
    return [v for v, w in page if w == u]


def routes(q, z, length, control):
    """Proposed single-payment chains. At B, retain no individual assignment."""
    pilot = list(G["PILOT"])
    if q == 2:
        pilot.extend((C, J))
    if q:
        pilot.append(X)
        if control != "miss":
            pilot.append(J)
    if control != "miss":
        pilot.append(B)
    mark = [W, H, 32670744]
    if z:
        mark.append(32670733)
        if z == 2:
            mark.extend((32670734, 32670733))
        mark.append(32670744)
    mark.extend((32670751, 32670746, 32670741, U))
    if control != "no-marker":
        mark.append(B)
    science = list(R["S"][1:])
    if length != 12:
        science = science[:5] + science[-3:]
    if length == 10:
        science[-1:] = [33358336, M, W]
    second = [B, U, 32670741, 32670746, 32670751, K, 32670751, 32670744, H, W]
    assert len(science) == length and len(second) == 10
    return pilot, mark, science, second


def prefixes(pages, slots, case, flip_b, flip_w):
    """Predict each local prefix through the first W return from the two paths."""
    pilot, mark, science, second = routes(*case)
    ends = sorted(len(path)-1 for path in (pilot, mark) if path[-1] == B)
    paths = [(0, mark), (0, pilot), (ends[0], science)]
    if len(ends) == 2:
        paths.append((ends[1], second))
    stop = min(start + len(path)-1 for start, path in paths if path[-1] == W)
    expected = defaultdict(list)
    for start, path in paths:
        for step, (u, v) in enumerate(zip(path, path[1:]), start+1):
            if step > stop:
                break
            expected[u].append((step, 0, (u, v)))
            slot = slots[str(v)].index(u)
            if (v == B and flip_b) or (v == W and flip_w):
                slot = 2-slot
            expected[v].append((step, slot, (u, v)))
    for u, entries in expected.items():
        # Stable ties preserve launch order W->H,V and B->K,U.
        prefix = [edge for _, _, edge in sorted(entries, key=lambda x: x[:2])]
        assert pages[u][:len(prefix)] == prefix, (case, u, prefix, pages[u])


def compare(panel, case):
    raw = panel["trials"]["/".join(map(str, case))]
    assert len(raw) == 4
    first_b, first_w = [], []
    for (flip_b, flip_w), words in zip(product(range(2), repeat=2), raw, strict=True):
        drain = None if case[-1] == "no-marker" else (33358354, 33358365)
        pages = R["decode"](words, panel["slots"], flip_w, flip_b, drain)
        b = inbound(pages[B], B)
        w = inbound(pages[W], W)
        assert b[0] == K and b[1] in (J, U) and w[0] in (H, M)
        first_b.append(b[1])
        first_w.append(w[0])
        prefixes(pages, panel["slots"], case, flip_b, flip_w)
    assert first_b[::2] == first_b[1::2]
    assert first_w[:2] == first_w[2:]
    return (first_b[0] if first_b[0] == first_b[2] else None,
            first_w[0] if first_w[0] == first_w[1] else None)


def check(panels):
    assert len(panels) == 2
    tally = Counter()
    for panel in panels:
        assert len(panel["trials"]) == 31
        for q, z, length in product(range(3), range(3), (8, 10, 12)):
            b, w = compare(panel, (q, z, length, "both"))
            g = q-z-1
            assert b == (J if g < 0 else U if g > 0 else None)
            diff = length-10-2*abs(g)
            assert w == (M if diff < 0 else H if diff > 0 else None)
            tally[b, w] += 1
        for q in (1, 2):
            for control, inlet in (("miss", U), ("no-marker", J)):
                assert compare(panel, (q, q-1, 10, control)) == (inlet, M)
    return tally


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(load()))

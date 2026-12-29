"""Audit local arrivals, then infer which timing models can give those orders."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
peers = R["peers"]
J, X, T, S, H, DUMP = (R[k] for k in ("J", "X", "T", "S", "H", "DUMP"))
lines = [[int(v) for v in line.split()] for line in (HERE / "guides.txt").read_text().splitlines()]
edges = list(zip(lines[0][::2], lines[0][1::2], strict=True))
SWITCHES = (32674330, 33360926, 33360914, 32674418, 33363992, 32674416, 33363969)


def load():
    return json.loads(gzip.decompress((HERE / "extended.json.gz").read_bytes()))


def selected(setting):
    if not setting.startswith("mask"):
        return edges[:int(setting)]
    bits = int(setting[4:])
    off = {u for i, u in enumerate(SWITCHES) if not bits & (1 << i)}
    return [(u, v) for u, v in edges if v not in off]


def expected(arm, branches, n):
    """Expand a walk recursively, without advancing hands or reading service data."""
    guide = lines[n+1]
    assert len(set(guide)) == len(guide) == 15+2*n
    assert guide[:2] == list(H[:2]) and guide[-2:] == list(H[-2:])
    children = defaultdict(list)
    used = set(S) | set(guide) | {X, DUMP, 32674328, 33358336}
    assert len(used) == len(S) + len(guide) + 2
    for u, v in branches:
        assert (u == S[8] or u in children) and v not in used
        used.add(v)
        children[u].insert(0, v)
        children[v] = []
    if arm == "before":
        children[S[7]] = [32674328]
    if arm == "after":
        children[S[11]] = [33358336]
    science = []

    def visit(u):
        science.append(u)
        for v in children[u]:
            visit(v)
            science.append(u)

    for u in S:
        visit(u)
    pages = defaultdict(list)

    def pay(u, v):
        pages[u].append((u, v))
        pages[v].append((u, v))

    if arm in ("return", "miss"):
        pay(J, guide[1])
        pay(J, X)
        if arm == "return":
            pay(X, J)
            pay(J, science[1])
    else:
        pay(J, science[1])
        pay(J, guide[1])
    for walk in (guide, science) if arm != "miss" else (guide,):
        for u, v in zip(walk[1:], walk[2:]):
            pay(u, v)
    if arm != "miss":
        pay(T, H[-2])
        pay(H[-2], DUMP)
    return pages


def order(panel, arm, setting, n):
    trials = panel["trials"][f"{arm}/{setting}/{n}"]
    want = expected(arm, selected(setting), n)
    target = want.pop(T)
    first = []
    assert len(trials) == 2
    for flip, (funding, raw) in enumerate(trials):
        assert funding == [[0, [2]]]
        pages = R["decode"](raw, panel["slots"], flip)
        page = pages.pop(T)
        assert pages == want
        assert sorted(page[:2]) == sorted(target[:2]) and page[2:] == target[2:]
        first.append(page[0][0])
    if arm == "miss":
        assert first == [H[-2]]*2
        return "single"
    if first[0] != first[1]:
        assert first == sorted((S[-2], H[-2]), key=panel["slots"][str(T)].index)
        return "tie"
    return "science" if first[0] == S[-2] else "reference"


def settings():
    for m in range(25):
        for n in range(25):
            if abs(m-n) <= 1:
                yield str(m), n
    for size in (0, 1, 2, 3, 6, 7):
        for pick in combinations(range(7), size):
            mask = sum(1 << i for i in pick)
            for n in ((17+size,) if size in (2, 3) else (17, 23)):
                yield f"mask{mask}", n


def windows(k, common=False):
    """Envelope for positive duration ratios with two or one stable widths."""
    if k <= 1:
        raise ValueError("At least two independent crossings required")
    upper = Fraction(k+2, k) if common else Fraction(k+1, k-1)
    return 1/upper, upper


def crossed_bounds(k):
    """Include the opposite crossings with science fixed and reference changed."""
    if k <= 1:
        raise ValueError("At least two independent crossings required")
    upper = Fraction(k+1, k)**2
    return 1/upper, upper


def limiting_example(k, delta, shared):
    """Construct two exact rational tables near the two stronger upper limits."""
    assert k >= 2 and delta > 0
    end = k+1+2*k*delta
    direct = [0] + [Fraction(i+1, 2)+i*delta for i in range(1, 2*k)] + [end]
    other = direct if shared else [i*end/(2*k) for i in range(2*k+1)]
    width = Fraction(1) if shared else Fraction(k+1, k)
    for guide, w, low, high in ((direct, Fraction(1), 1, end),
                                (other, width, 0, end+width)):
        dates = [low] + [h+w/2 for h in guide[1:-1]] + [high]
        for i, t in enumerate(dates):
            assert guide[i] <= t <= guide[i]+w
            if i:
                assert t > guide[i-1]+w
            if i < 2*k:
                assert t < guide[i+1]
    return (end+width)/(end-1)


def switch_bounds(count):
    if count <= 2:
        raise ValueError("At least three switches required")
    return Fraction(count-2, count), Fraction(count, count-2)


def alternative(m, n, reflected, factor):
    """An order-compatible reconstruction with nonstationary detector widths."""
    assert factor >= 1
    base = int(factor)+1
    arrival = base**m * (factor if reflected else 1)
    lo, hi = base**n, factor * base**n
    return "science" if arrival < lo else "reference" if arrival > hi else "tie"


def check_pair(small, large):
    """Keep both charts. Require identical histories expressed in physical names."""
    assert small["trials"].keys() == large["trials"].keys()
    assert small["slots"].keys() == large["slots"].keys()
    changes = {}
    for key, chart in small["slots"].items():
        other = large["slots"][key]
        if chart != other:
            changes[key] = (chart, other)
            assert chart[-1] is None and len(chart) == len(other) == 3
            assert set(other) == set(peers(int(key)))
            assert [v for v in other if v in chart] == chart[:2]
    changed = Counter()
    for key, trials in small["trials"].items():
        matched = zip(trials, large["trials"][key], strict=True)
        for flip, ((a, raw), (b, copy)) in enumerate(matched):
            assert a == b and raw.keys() == copy.keys()
            changed.update(u for u in raw if raw[u] != copy[u])
            left = R["decode"](raw, small["slots"], flip)
            right = R["decode"](copy, large["slots"], flip)
            assert left == right
    assert changed.keys() <= changes.keys()
    return changes, changed


def check(panels):
    assert len(panels) == 4
    for i in (0, 1):
        check_pair(panels[i], panels[i+2])
    first = score(panels[:2])
    assert score(panels[2:]) == first
    return first


def score(panels):
    assert len(panels) == 2 and len(edges) == 24 and len(lines) == 26
    tally = Counter()
    for panel in panels:
        assert len(panel["trials"]) == 486
        for arm in ("before", "after", "return"):
            repeated = {}
            for setting, n in settings():
                obs = order(panel, arm, setting, n)
                active = tuple(selected(setting))
                m = len(active)
                assert obs == ("tie" if m == n else "science" if m < n else "reference")
                assert alternative(m, n, arm == "return", Fraction(3, 2)) == obs
                raw = panel["trials"][f"{arm}/{setting}/{n}"]
                assert repeated.setdefault((active, n), raw) == raw
                tally["switch" if setting.startswith("mask") else "ladder", obs] += 1
            tally["distinct", arm] += len(repeated)
        for n in (0, 12, 24):
            assert order(panel, "miss", str(n), n) == "single"
            tally["miss"] += 1
    return tally


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    archive = load()
    for i in (0, 1):
        print("Slot changes:", check_pair(archive[i], archive[i+2]))
    print(check(archive))
    print("Registered, crossed, common inner reference, additive switches:",
          windows(12), crossed_bounds(12), windows(12, True), switch_bounds(7))

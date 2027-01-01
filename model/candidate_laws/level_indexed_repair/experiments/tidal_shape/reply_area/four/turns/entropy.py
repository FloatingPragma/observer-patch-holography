"""The available doors at B and the joint incidence of its three contacts."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

T = run_path(str(Path(__file__).with_name("read.py")))
P, E, R = T["P"], T["E"], T["R"]


def inspect(hist, doors, w, control=False):
    """Prove equality or measure the exact deficit in units of ln 2."""
    u = 2 - w
    frequencies = Counter()
    groups = defaultdict(Counter)
    marginal = Counter()
    for s, n in hist.items():
        if not n:
            continue
        j = tuple(doors[i][v] for i, v in enumerate(s))
        assert j[1] in (4, u, w)
        links = (j[u] == 1 or j[1] == u, j[1] == 4, j[w] == 1 or j[1] == w)
        k = sum(links)
        assert k == 1 + (j[u] == 1) + (j[w] == 1)
        # (4-k) (3/2)^choose(k,2) = 3 (9/8)^[k=3]
        assert (4 - k) * F(3, 2) ** (k * (k - 1) // 2) == 3 * F(9, 8) ** (k == 3)
        frequencies[links] += n
        marginal[j[1]] += n
        groups[s[u], s[w]][j[1]] += n
    deficit = 0
    for (x, z), outcomes in groups.items():
        allowed = {4}
        if doors[u][x] != 1:
            allowed.add(u)
        if doors[w][z] != 1:
            allowed.add(w)
        if set(outcomes) != allowed or len(set(outcomes.values())) != 1:
            assert control and len(allowed) == 2 and len(outcomes) == 1
            deficit += outcomes.total()
    assert deficit == (12 if control else 0)
    n = frequencies.total()
    q = F(sum(t * sum(k) * (sum(k) - 1) // 2 for k, t in frequencies.items()), n)
    v = F(frequencies[True, True, True], n)
    return q, v, frequencies, marginal, {k: v.total() for k, v in groups.items()}


def rival(tour, doors, w):
    """Keep all incident bond patterns and both marginals. Change dependence."""
    u = 2 - w
    selected = doors[u].index(-1 if u == 0 else 4)
    counts = Counter(tour)
    for s in tour:
        if doors[w][s[w]] == 1 and doors[u][s[u]] != 1:
            target = u if s[u] == selected else 4
            counts[s] = 2 if doors[1][s[1]] == target else 0
    assert counts.total() == 55
    assert inspect(counts, doors, w, True) == inspect(Counter(tour), doors, w)


def check():
    archive = json.loads(decompress((T["HERE"].parent / "books.json.gz").read_bytes()))
    seen = {}
    cases = 0
    repeats = {}
    for row in archive:
        if row["funds"] != 5400:
            continue
        w, doors, words, n, over = E["R"]["replay"](row)
        assert over == 0
        tour = E["R"]["trips"](doors, words, n)[81:136]
        rival(tour, doors, w)
        for label, m in P["DRIVES"].items():
            hist = Counter({s: m[P["flags"](s, doors, w)] for s in tour})
            q, v, *_ = inspect(hist, doors, w)
            c = Counter()
            for s, count in hist.items():
                for event in R["chains"](s, doors, w)[1]:
                    c[event] += count
            p = E["probabilities"](c)
            a, cc = E["geometry"](p)
            # Independent terminal path comparison in the O,U,B,W chart.
            m3 = [r[:3] for r in R["matrix"](p, 1)[:3]]
            change = ((1, -1, 0), (0, -1, 0), (0, -1, 1))
            g = R["multiply"](
                R["multiply"](change, m3), tuple(zip(*change, strict=True))
            )
            assert R["det"](g) == v == F(3, 55)
            for i, j, name in ((0, 1, "bl"), (1, 2, "br"), (0, 2, "lr")):
                assert g[i][i] * g[j][j] - g[i][j] ** 2 == p[name]
            assert q == p["bl"] + p["br"] + p["lr"] == v * (2 * a + 2 * cc - 1)
            assert seen.setdefault(label, q) == q
            # One advance at each position per complete ordinary sweep.
            sweeps = T["CP"]["SWEEPS"].get(label, 1)
            advancing = Counter({s: sweeps for s in tour})
            assert inspect(advancing, doors, w)[:2] == (F(31, 55), v)
            extra = hist - advancing
            if label != "base":
                h = extra.total()
                assert h == hist.total() - 55 * sweeps
                qr, vr, *_ = inspect(extra, doors, w)
                assert vr == v and qr * h + 31 * sweeps == q * hist.total()
                assert repeats.setdefault(label, qr) == qr
                # A necessary determinant identity for one work ruler.
                count = Counter()
                for s, n in extra.items():
                    for event in E["sample"](s, doors, w)[1]:
                        count[event] += n
                pr = E["probabilities"](count)
                assert pr["volume"] == v and pr["uw"] == 3 * v
                ar, cr = pr["bw"] / v, pr["ub"] / v
                lam = F(hist.total(), h)
                defect = 3 * ar * cr - ar - cr - 1 / v
                assert defect == 3 * lam * (lam - 1) * (a - 3) * (cc - F(8, 3)) < 0
                assert E["geometry"](pr) is None
            cases += 1
    assert cases == 72 and seen["base"] == F(31, 55)
    assert len(repeats) == 5
    print("Repeats only", repeats)
    print("72 equalities and 12 matched controls. Pair sums", seen)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

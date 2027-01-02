"""Payment paths and common local calendars for the positive range test."""

from bisect import bisect_left
from collections import Counter, deque
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE / "motion.py"))
BASE = CLOCK["BASE"]
LEGS = CLOCK["LEGS"]
BOUNDS = run_path(str(HERE / "ratio.py"))["bounds"]


def changed():
    sky = HERE.parents[2] / "experiments/tidal_shape/registration/sky"
    grant = run_path(str(sky / "grant.py"))
    data = decompress((sky / "grant.jsonl.gz").read_bytes())
    assert sha256(data).hexdigest() == grant["DIGEST"]
    rows = [json.loads(line) for line in data.splitlines()]
    assert [tuple(row[:6]) for row in rows] == list(grant["cases"]())
    return rows


def last_path(books, k, m):
    # c and d are the directed ordinals of the two actual payments.
    rev = LEGS(books, 21, 8)
    ret = LEGS(books, 8, 19)
    out = [i for i, _ in ret]
    for c, (h, i) in enumerate(rev, 1):
        if h == m + 1:
            v = bisect_left(out, i)
            if v < len(ret) and ret[v][1] == k + 1:
                return c, v + 1, i, out[v]
    raise AssertionError("No late path")


def add(edges, lower, upper, roots, books, k):
    # Nodes for the six uncalibrated sites are signed local prefixes.
    # The two calibrated sites contribute lower and upper bounds.
    waiting = {}
    for site, book in books.items():
        node = roots.setdefault(site, {})
        counts = Counter()
        prev = None
        receipt = 0
        for symbol in book:
            receipt += symbol > 0
            if site in (19, 21):
                curr = (site, receipt, k)
            else:
                if symbol not in node:
                    node[symbol] = (len(edges), {})
                    edges.append(set())
                curr, node = node[symbol]
                if prev is not None:
                    edges[prev].add(curr)
                prev = curr
            if symbol == -42:
                continue
            counts[symbol] += 1
            pair = (symbol, site) if symbol > 0 else (site, -symbol)
            key = (*pair, counts[symbol])
            if key not in waiting:
                waiting[key] = curr
                continue
            other = waiting.pop(key)
            u, v = (other, curr) if symbol > 0 else (curr, other)
            if isinstance(u, tuple):
                assert isinstance(v, int)
                lower.setdefault(v, set()).add(u)
            elif isinstance(v, tuple):
                upper.setdefault(u, set()).add(v)
            else:
                edges[u].add(v)
    assert not waiting


def paths(edges, lower, upper):
    # Carry only the latest lower index per clock and alignment. This
    # dominates all earlier ones with the same source under every profile.
    indeg = Counter(v for row in edges for v in row)
    queue = deque(u for u in range(len(edges)) if not indeg[u])
    active = {}
    reached = 0
    margins = Counter()
    while queue:
        u = queue.popleft()
        reached += 1
        tags = active.pop(u, {})
        for a, i, k in lower.get(u, ()):
            if i:
                tags[a, k] = max(i, tags.get((a, k), 0))
        for b, j, r in upper.get(u, ()):
            for (a, k), i in tags.items():
                margins[a, b] += 1
                if a == b:
                    assert i < j
                elif a == 19:
                    slack = 2 * j - 3 * i - 2
                    assert slack >= 0 and (slack or i >= r)
                else:
                    slack = 3 * j - 2 * i + 1
                    assert slack >= 0 and (slack or (k == r and j >= k - 1))
        for v in edges[u]:
            info = active.setdefault(v, {})
            for key, i in tags.items():
                info[key] = max(i, info.get(key, 0))
            indeg[v] -= 1
            if not indeg[v]:
                queue.append(v)
    assert reached == len(edges)
    assert len(margins) == 4
    print(reached, "prefixes", margins)


def numerical():
    """Interval certificates for MARGIN.md and PAID_PAIR.md in P units."""
    lam, x = Q(".334"), Q(".0036")
    t = Q(".667")
    eps = Q(".00000072")
    sigma = Q(".00000073")
    assert BOUNDS(Q(".0035974123602"), t, 1)[1] < lam
    assert BOUNDS(Q(".0035974123603"), t, 1)[0] > lam
    assert BOUNDS(x, t + eps, 1)[1] < lam < BOUNDS(x, t, 1)[0]
    assert BOUNDS(x, 0, Q("1.00139") / 3)[1] < lam
    # Endpoint chord, total slack, clock ratio and pulse deficit
    a = Q(".00035")
    assert lam * 2 * eps / (Q(".00139") + 2 * eps) < a
    assert eps / (1 - x) < sigma
    assert t - x * a * a / 4 > Q(".6669999998")
    assert t + eps < Q(".66700073")
    assert 3 * Q(".6669999998") - 2 - 2 * eps > Q(".0009985")
    assert 3 * Q(".66700073") - 2 + sigma < Q(".001003")
    width = Q(".332")
    deficit = Q(".0000045")
    assert (lam - a) * (1 - x) > width and 2 * sigma / width < deficit
    assert (1 + lam - a) / 2 > Q(".6668")
    # Long leg and bearing
    length = lam / 2
    angle = Q(".00296")
    assert sigma / length < angle**2 / 2 - angle**4 / 24
    duration = Q(".16604")
    assert (length - a - sigma) * (1 - x) > duration
    drift = duration * (x * (Q(".6668") + duration / 2) - deficit) - sigma
    assert drift > Q(".000446")
    print("E* within (0.0035974123602, 0.0035974123603), drift >", drift)


def check():
    numerical()
    t, c, u = [BASE[k] for k in "TCU"]
    seen = Counter()
    witnesses = Counter()
    edges, lower, upper, roots = [], {}, {}, {}
    for panel, factory in enumerate(
        (
            t["records"],
            c["records"],
            lambda: u["records"](t),
            CLOCK["PATHS"]["MENU"]["PANEL"]["records"],
            changed,
        )
    ):
        for row in factory():
            key = CLOCK["events"](row)
            seen[panel, key is not None] += 1
            if key is None:
                continue
            k, n = key
            m = 1 + 3 * k // 2
            books = BASE["decode"](row)
            a, b = LEGS(books, 19, 8), LEGS(books, 8, 19)
            assert CLOCK["PATHS"]["select"](
                a, b, LEGS(books, 8, 21), LEGS(books, 21, 8)
            ) == (k, m)
            assert k % 2 == 0 and 22 <= k <= 56 and n <= 102
            assert sum(w > 0 for w in books[21]) < 200
            before = last_path(books, k - 2, m - 3)
            after = last_path(books, k, m)
            assert all(x < y for x, y in zip(before, after, strict=True))
            assert before[:2] == (k // 2, k - 1)
            assert after[:2] == (k // 2 + 1, k + 1)
            witnesses[k, before, after] += 1
            add(edges, lower, upper, roots, books, k)
    print("Panels", seen, flush=True)
    print("Payment pairs", witnesses, flush=True)
    for side in (False, True):
        assert [seen[p, side] for p in range(5)] == [192, 32, 128, 144, 6]
    paths(edges, lower, upper)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

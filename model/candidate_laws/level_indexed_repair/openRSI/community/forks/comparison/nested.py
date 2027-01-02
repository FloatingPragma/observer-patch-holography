"""Read direct echoes from signed records, then compare with the ADVANCE work lengths."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "advance.py"))
S = A["SRC"]
D, X, HOMES = S["D"], S["X"], S["ALL"]
C = 33
assert D[C] == (96, 38, 0)


def direction(u, code, peers):
    return D[u][code] if code < 3 else peers[u][code - 3]


def read(raw, peers, menu):
    """Only signed payment events, local grants and their directed contacts."""
    books = {u: bytes.fromhex(s) for u, s in zip(HOMES, raw, strict=True)}
    grants = dict(zip(A["BUYERS"], menu, strict=True))
    lines, spans = {}, []
    for u, w in books.items():
        lines[u] = [(direction(u, d, peers), d < 3) for d in w]
        free = grants.get(u, 0)
        for i, (v, out) in enumerate(lines[u]):
            # A return is isolated if the receipt at u is necessary and the
            # immediately following local event sends back to the caller.
            if u in D[C] and v == C and not out and not free:
                if i + 1 < len(w) and lines[u][i + 1] == (C, True):
                    spans.append((u, i))
            free += -1 if out else 1
            assert free >= 0
        assert free == 0

    # For every internal edge, the two directions interleave in the same
    # order at both endpoints. This is stronger than separately matching totals.
    match = {}
    for u in HOMES:
        for v in D[u]:
            if v == X or v < u:
                continue
            left = [(i, out) for i, (w, out) in enumerate(lines[u]) if w == v]
            right = [(j, out) for j, (w, out) in enumerate(lines[v]) if w == u]
            for (i, a), (j, b) in zip(left, right, strict=True):
                assert a != b
                match[u, i] = j
                match[v, j] = i

    echoes = sorted((match[u, i], match[u, i + 1], u) for u, i in spans)
    assert all(b < d for (_, b, _), (d, _, _) in pairwise(echoes))
    inside = Counter()
    samples = set()
    for a, b, u in echoes:
        assert lines[C][a] == (u, True) and lines[C][b] == (u, False) and a < b
        mid = lines[C][a + 1 : b]
        assert not any(not x and y for (_, x), (_, y) in pairwise(mid))
        paid = {v for v, out in mid if out}
        received = {v for v, out in mid if not out}
        assert u not in paid | received
        inside.update((u, v) for v in paid & received)
        if u == 96:
            samples.add(tuple(lines[C][a + 1 : b + 1]))

    # A recurring clean echo can differ by just one extra debit to 38.
    assert any(((38, True),) + s in samples for s in samples)
    return Counter(u for a, b, u in echoes), inside, samples, lines, match


def work(gamma):
    """The competing range hypothesis uses the panel in ADVANCE, separately."""
    a, b, c = (1 / (3 - g) for g in gamma)
    r = (1 / (3 - 1 / (F(8, 3) - 1 / (3 - a))), 1 / (3 - F(144, 329) - b), 1 / (3 - c))
    return dict(zip(D[C], S["volumes"](r)[:3], strict=True))


def threshold(squared, inside):
    # Each clean relay with an inner passage v must occupy a fraction
    # greater than 1-sqrt(g_relay/g_v) of the relay's total echo interval.
    return min([F(1)] + [squared[u] / squared[v] for u, v in inside])


def check():
    data = decompress((HERE / "advance.gz").read_bytes())
    assert sha256(data).hexdigest() == A["DIGEST"]
    raw = decompress((HERE.parent / "doors.gz").read_bytes())
    assert sha256(raw).hexdigest() == S["OLD"]["DIGEST"]
    openings = [row for row in json.loads(raw) if row["extended"]]
    assert [row["reverse"] for row in openings] == [False, True]
    for row, purchase in zip(openings, json.loads(data), strict=True):
        rev = row["reverse"]
        peers = dict(zip(HOMES, row["incoming"], strict=True))
        measured = []
        for k, (entry, menu) in enumerate(
            zip(purchase[:16], A["MENU"][:16], strict=True)
        ):
            counts, inside, samples, lines, match = read(entry, peers, menu)
            if not rev and k == 0:
                assert lines[33][122:126] == [
                    (96, True),
                    (38, True),
                    (38, False),
                    (96, False),
                ]
                assert [match[33, j] + 1 for j in range(122, 126)] == [86, 127, 129, 87]
                final = ((38, False), (96, False))
                assert {final, ((0, False),) + final} <= samples
            measured.append((counts, inside))

        # Only now consult the independent work comparison.
        for group, label in enumerate("ABCD"):
            g = work(A["RATES"][group])
            block = measured[4 * group : 4 * group + 4]
            summary = sum((x for x, y in block), Counter())
            nesting = sum((y for x, y in block), Counter())
            for counts, inside in block:
                if rev:
                    assert threshold(g, inside) == 1
                else:
                    assert inside[96, 38] and g[96] < g[38]
                    assert threshold(g, inside) == g[96] / g[38]
                    # Each other enclosing relay, if any, is slower than
                    # its inner passage. Hence this also sets the common wait.
                    assert all(u == 96 or g[u] >= g[v] for u, v in inside)
                assert threshold(dict.fromkeys(D[C], F(1)), inside) == 1
            factor = threshold(g, nesting)
            floor = 10**10 - 1 - isqrt(10**20 * factor.numerator // factor.denominator)
            if not rev:
                assert (
                    (1 - F(floor + 1, 10**10)) ** 2
                    < factor
                    < (1 - F(floor, 10**10)) ** 2
                )
            print(
                label,
                rev,
                dict(summary),
                dict(nesting),
                "fraction floor x1e10",
                0 if rev else floor,
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()

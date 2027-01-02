"""One emission of each label, first receipts in both orders. See TWO_ORDERS.md."""

from bz2 import decompress
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_two_orders.py"))
F = run_path(str(HERE / "listener.py"))
S, T, D, H = A["PROBES"]
K = A["K"]
C, B = 4650, 4646
SITES = [5266, 3806, 5252, T, S]
DIGEST = "837babd57bfb9a6bdf28d594b56d515301ee2ab2c199e975355cea05f2e8c8c5"
PLAN = "36af792a588541c6e7f0fceb4d36fc76cdfb30d8b306f36ef53d22d5cf1aef17"


def ancestors(w, matched, u, i):
    todo = [(u, i)]
    seen = {}
    while todo:
        u, i = todo.pop()
        start = seen.get(u, 0)
        if i < start:
            continue
        seen[u] = i + 1
        todo.extend(matched[u, k] for k in range(start, i + 1) if w[u][k] % 8 >= 3)
    return seen


def prefix(w, fields, u, n):
    code = bytes(w[u][:n])
    assert len(code) == n
    return code, fields[u][: sum(x % 8 >= 3 for x in code)]


def check_fields(w, slots, fields):
    for u, packets in fields.items():
        received = [x for x in w[u] if x % 8 >= 3]
        for x, row in zip(received, packets, strict=True):
            assert len(row) == 14 and row[:2] == [slots[u][x % 8 - 3], x >> 3]


def first(w, u, bit):
    return next(i for i, x in enumerate(w[u]) if x % 8 >= 3 and x & bit)


def first_routes(w, matched, u, bit, home):
    # Keep every first supplier in the intake containing the first receipt.
    if u == home:
        return {(u,)}
    i = first(w, u, bit)
    result = set()
    for k in range(i, len(w[u])):
        if w[u][k] % 8 < 3:
            break
        if w[u][k] & bit:
            v, _ = matched[u, k]
            for p in first_routes(w, matched, v, bit, home):
                result.add(p + (u,))
    return result


def record(w, matched, slots, links, arm, mute):
    active = [(S, 128, 1, 4033), (T, 64, 3, 5317)]
    assert any(x % 8 == 3 + slots[H].index(B) for x in w[H][:6]) == (arm == B)
    for src, bit, j, v in active:
        assert w[src][j] % 8 == links[src].index(v)
        assert ancestors(w, matched, src, j)[H] >= 6
        assert all(x % 8 < 3 or not x & (128 + 64) for x in w[src][:j])
    if mute:
        assert all(not x & 128 for word in w.values() for x in word)
        active = active[1:]
    paths = {}
    dates = []
    for u, other in ((H, D), (D, H)):
        hits = []
        for src, bit, j, v in active:
            i = first(w, u, bit)
            h, k = matched[u, i]
            assert h == {(H, S): 4228, (H, T): 4646, (D, S): 4220, (D, T): 4642}[u, src]
            assert w[h][k] >> 3 == w[u][i] >> 3
            # All carrying paths, including repeated contacts before this issue.
            seen = F["ancestors"](w, matched, (h, k), bit)
            assert {p for a, p in seen if a == src} == {j}
            assert not {u, other} & {a for a, p in seen}
            paths[src, u] = first_routes(w, matched, u, bit, src)
            hits.append(i)
        if not mute:
            a, b = hits
            assert (a < b) == ((arm == C) == (u == H))
            assert any(x % 8 < 3 for x in w[u][min(a, b) + 1 : max(a, b)])
            dates.extend(i + 1 for i in hits)
    return dates, paths


def archive(calibration=None):
    for filename, digest in [
        ("TWO_ORDERS_PLAN.md", PLAN),
        ("TWO_ORDERS_NATIVE_PLAN.md", A["PLAN"]),
    ]:
        assert sha256((HERE / filename).read_bytes()).hexdigest() == digest
    raw = decompress(A["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    sink, links, hand, _, loads, menu, _ = A["R"]["A"]["load"]()
    stored = {}
    paths = {}
    for (mute, rev), row in zip(
        product((False, True), repeat=2), json.loads(raw), strict=True
    ):
        assert row[:4] == [571332, mute, rev, SITES]
        slots = {
            u: sorted((v for v in adj if v != sink), reverse=rev)
            for u, adj in links.items()
        }
        bits = dict(zip(SITES, (1, 2, 4, 8, 0 if mute else 16), strict=True))
        base = {u: [int(u not in loads), hand[u], bits.get(u, 0)] for u in links}
        lane = 0
        grants = [menu["low"]] + [Counter(g) for g in A["R"]["common"]()]
        for g, log in zip(grants, row[4], strict=True):
            w, _, lane = F["replay"](links, slots, base, g, log, lane)
            assert not set(w) & {T, H, D}
            assert all(x % 8 >= 3 and x >> 3 == 0 for x in w.get(S, []))
        vacant = {u for u, s in base.items() if s[0] == 0}
        assert len(vacant) == 59 and A["NEAR"] <= vacant
        original = {}
        for (n, load), (a, b, posts, inputs) in zip(
            A["settings"](vacant), row[5], strict=True
        ):
            assert n == a and b == load
            arm = load[0]
            state = {u: s.copy() for u, s in base.items()}
            for u in load:
                assert state[u][0] == 0
                state[u][0] = 1
            w, matched, _ = F["replay"](links, slots, state, {K: n}, posts, 1, 60)
            assert sum(x % 8 < 3 for x in w[K]) == 90
            assert set(w).isdisjoint(vacant - A["NEAR"])
            assert (posts, inputs) == original.setdefault(arm, (posts, inputs))
            fields = dict(zip(A["PROBES"], inputs, strict=True))
            check_fields(w, slots, fields)
            for u, k in [(S, 2), (T, 4), (D, 24), (H, 4)]:
                pr = prefix(w, fields, u, k)
                assert pr == stored.setdefault((mute, rev, u), pr)
            assert bool(w[D][24] & 64) == (arm == C)
            wiped = {u: bytes(x & ~128 for x in word) for u, word in w.items()}
            assert wiped == stored.setdefault(("muted", rev, arm), wiped)
            dates, routes = record(w, matched, slots, links, arm, mute)
            for k, ps in routes.items():
                assert ps == paths.setdefault((arm, *k), ps)
            if not mute and len(load) == 1 and n == 90:
                if calibration is not None:
                    calibration[rev, arm] = (w, matched)
                print(
                    "Reversed priority",
                    rev,
                    "load",
                    arm,
                    "postings S,T at H then D",
                    dates,
                )
    return paths


def prices(paths):
    """Exact endpoints for the specified first-supplier paths only."""
    from fractions import Fraction as Q
    from itertools import pairwise

    assert paths[C, S, H] == paths[B, S, H]
    assert paths[C, S, D] == paths[B, S, D]
    (sh,) = paths[C, S, H]
    sd = paths[C, S, D]
    assert len(sd) == 3 and len(sh) == 10 and all(len(p) == 14 for p in sd)
    assert all(p[:7] == sh[:7] for p in sd)
    assert {p for p in sd if p[:9] == sh[:9]}
    assert all(p[-1] == D for p in sd)
    assert sh[6:] == (3828, 4027, 4228, H)
    assert len({p[7] for p in sd}) == 2
    stem = (T, 5317, 5088, 4865)
    assert paths[C, T, H] == {stem + (5084, 4861, 4642, 4433, 4646, H)}
    assert paths[C, T, D] == {stem + (5084, 4861, 4642, D)}
    assert paths[B, T, H] == {stem + (4646, H)}
    assert paths[B, T, D] == {stem + (4646, 4433, 4642, D)}

    def edges(p):
        return Counter(pairwise(p))

    # T at H minus T at D, on C minus B. This positive circuit
    # is the sum of all four observed gaps under the price hypothesis.
    loop = Counter()
    for arm, u, s in ((C, H, 1), (C, D, -1), (B, H, -1), (B, D, 1)):
        (p,) = paths[arm, T, u]
        if s == 1:
            loop.update(edges(p))
        else:
            loop.subtract(edges(p))
    ring = (4642, 4433, 4646, 4433, 4642)
    assert +loop == edges(ring) and not -loop

    # For every vector of prices in [1,r], B requires the difference
    # SH-SD-TH+TD to be positive. Count uncancelled positive/negative terms.
    (th,) = paths[B, T, H]
    (td,) = paths[B, T, D]
    bounds = []
    for p in sd:
        total = edges(sh) + edges(td)
        total.subtract(edges(p) + edges(th))
        bounds.append(((+total).total(), (-total).total()))
    assert sorted(bounds) == [(4, 6), (6, 8), (6, 8)]

    # Sharp examples with reciprocal prices. Check both endpoints
    # of a whole interval by linearity, including which S path wins.
    for floor, lag, expensive in (
        (Q(4, 3), 5, [sh[6:], td[4:]]),
        (Q(3, 2), Q(9, 2), [sh[8:], td[4:]]),
        (Q(13, 7), 0, [td]),
    ):
        high = {frozenset(e) for p in expensive for e in pairwise(p)}
        winners = []
        for r in (floor, (floor + 2) / 2):

            def value(p):
                return sum(r if frozenset(e) in high else 1 for e in pairwise(p))

            winners.append({p for p in sd if value(p) == min(map(value, sd))})
            if floor != Q(4, 3):
                assert len(winners[-1]) == 3
            gaps = []
            for arm, u in product((C, B), (H, D)):
                a = min(map(value, paths[arm, S, u]))
                b = lag + min(map(value, paths[arm, T, u]))
                gaps.append((b - a) if (arm == C) == (u == H) else (a - b))
            assert sum(gaps) == value(ring)
            assert min(gaps) == 0 if r == floor else min(gaps) > 0
        assert winners[0] == winners[1]
    print(
        "Strict lower limits on price ratios: 4/3, 3/2 with ties, 13/7 at equal epochs."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    prices(archive())

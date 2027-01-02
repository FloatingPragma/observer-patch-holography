"""Identify the two-funder family from two local tests. See GRANT_PAIR.md."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "crossed.py"))
H = run_path(str(HERE / "headline.py"))
DOORS, START = H["D"], H["S"]["START"][0]
ENDS = (19, 40)
FUNDERS = (3, 10, 8, 23)
LANES = tuple(
    tuple(i for i in DOORS if (i in H["LEFT"]) == left) for left in (True, False)
)
SPECIAL = {(2, 98, 1, 939), (0, 480, 2, 558), (0, 760, 1, 279)}


def allocations():
    """Every integer point of the crossed turn equations, including all splits."""
    for left in range(3, 625, 3):
        for right in range(3, 625 - left, 3):
            u, rem = divmod(3 * left + right, 8)
            if rem:
                continue
            v, rem = divmod(left + 3 * right, 8)
            assert not rem
            total = 1040 - 7 * (left + right) // 6
            lo = max((left + total + 3) // 4, total - (8 * right // 3 - v))
            hi = min((3 * total - right) // 4, 8 * left // 3 - u)
            for s in range(lo, hi + 1):
                t = total - s
                grants = (
                    3 * s - t - left,
                    3 * t - s - right,
                    8 * left // 3 - u - s,
                    8 * right // 3 - v - t,
                )
                assert min(grants) >= 0 and sum(grants) == 1040
                assert grants[2] + grants[3] == 10 * (left + right) // 3 - 1040
                assert (grants[2] + grants[3]) % 20 == 0
                yield grants, (left, right)


def service(grants, reverse, q, finish=False):
    """Signed postings using the registered payment rule. Omit passive payloads."""
    hands = dict(zip(DOORS, START, strict=True))
    extra = dict.fromkeys(DOORS, 0)
    extra.update(zip(FUNDERS, grants, strict=True))
    books = {u: bytearray() for u in DOORS}
    phase = 0
    while any(extra.values()):
        sends = []
        for u in LANES[phase]:
            for _ in range(min(extra[u], 3)):
                k = hands[u]
                books[u].append(k)
                hands[u] = (k + 1) % 3
                extra[u] -= 1
                v = DOORS[u][k]
                if v:
                    sends.append((u, v))
        for u, v in sorted(sends, reverse=reverse):
            books[v].append(3 + H["S"]["SLOTS"][reverse, v].index(u))
            extra[v] += 1
        # An endpoint has one incoming door and cannot receive twice in one half.
        for _, v in sends:
            if v in ENDS and books[v].count(3) == 1:
                extra[v] += q
        phase = 1 - phase
        if not finish and all(books[v].count(3) >= 2 for v in ENDS):
            break
    return books


def answer(books):
    """Count only issues between first and second local receipts."""
    values = []
    for v in ENDS:
        assert books[v][0] == 3
        n = books[v].index(3, 1) - 1
        assert all(k < 3 for k in books[v][1 : n + 1])
        values.append(n)
    return tuple(values)


def verify_opening(panel):
    """Check the no-probe prefix against native signatures at both priorities."""
    data = C["READ"](HERE / "crossed.json.gz", C["DIGESTS"]["crossed"])
    donor = {}
    for reverse, (key, opening, rows) in zip((False, True), data, strict=True):
        assert key == [reverse, 0, 0, 0, 113, 118] and opening == [121, 122]
        seen = set()
        for g, words, marks in rows:
            if sum(g) != 1040:
                continue
            p = panel[tuple(g)]
            assert tuple(map(len, marks)) == p
            seen.add(p)
            books = service(g, reverse, 0)
            assert answer(books) == (1, 1)
            for u, raw in zip(DOORS, words, strict=True):
                signed = bytes.fromhex(raw)
                assert signed.startswith(books[u])
                if u == 3 and not any(g[2:]):
                    issued = sum(k < 3 for k in signed)
                    donor[reverse, tuple(g)] = Fraction(
                        2 * issued - len(signed), issued
                    )
        assert seen == set(panel.values())
    assert len(donor) == 22
    return donor


def check():
    assert tuple(DOORS) == tuple(C["D"]) and DOORS == C["D"]
    assert DOORS[19] == (0, 0, 8) and DOORS[40] == (0, 0, 23)
    panel = {}
    for g, p in allocations():
        assert g not in panel
        panel[g] = p
    assert len(panel) == 90907 and len(set(panel.values())) == 1327
    donor = verify_opening(panel)
    # After a complete unprobed purchase the six added units can be
    # stabilized in isolation. Verify the increment in both deposit orders.
    for order in (ENDS, ENDS[::-1]):
        hand = dict(zip(DOORS, START, strict=True))
        delta = Counter()
        for v in order:
            for _ in range(3):
                more = H["S"]["pay"](hand, v)
                for i in ENDS:
                    delta[i] += more[i].count(3)
        assert delta == Counter({19: 1, 40: 1})

    for reverse in (False, True):
        table = Counter()
        both = set()
        for g, (left, right) in panel.items():
            pair = answer(service(g, reverse, 3))
            table[pair] += 1
            assert (pair[0] == 4) == (g[2] == 0 or g in SPECIAL)
            assert (pair[1] == 4) == (g[3] <= 1)
            assert (pair == (4, 4)) == (g[2:] == (0, 0))
            if pair == (4, 4):
                both.add(g)
                trial = service(g, reverse, 3, finish=True)
                assert answer(trial) == pair
                post = trial[19].count(3)
                j, residue = divmod(post - 97, 12)
                x = 104 * j
                assert residue == 0 and x == g[0]
                assert (
                    trial[40].count(3) == 217 - 12 * j == right + 1 and post == left + 1
                )
                assert Fraction(104 * x, 60216 + 87 * x) == donor[reverse, g]
        assert both == {(x, 1040 - x, 0, 0) for x in range(0, 1041, 104)}
        assert table == Counter({(3, 3): 90125, (3, 4): 512, (4, 3): 259, (4, 4): 11})
        for k, expected in ((-20, (3, 4)), (0, (3, 3)), (20, (4, 3))):
            g = (500 + 4 * k, 500 - 4 * k, 20 - k, 20 + k)
            assert panel[g] == (162, 162)
            for q in range(4):
                trial = service(g, reverse, q, finish=True)
                assert answer(trial) == (expected if q == 3 else (q + 1, q + 1))
                if q == 3:
                    assert tuple(trial[i].count(3) for i in ENDS) == (163, 163)
        print(
            "Reversed",
            reverse,
            len(panel),
            "complete-turn allocations.",
            dict(sorted(table.items())),
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()

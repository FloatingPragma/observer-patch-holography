"""What the paired returns imply when a switch may add an unknown delay."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "doors.py"))
N = run_path(str(HERE / "nested.py"))
F, O = D["F"], D["O"]
LONG = "ecc41db7cc98fa9bca5de1cce781543b59cbbf28a8b5b29ee1e44de10344ebb0"
SHORT = "f4106aefea759ae8efb1c164e78d51382c02175db876476d5c2dfee232c1cb04"


def counts(route):
    visits = Counter(route[1:-1])
    assert max(visits.values()) <= 3
    by_count = Counter(visits.values())
    return tuple(by_count[j] for j in (1, 2, 3))


def panel(near, reverse, rows):
    links, hand, _, excluded, _ = F["opening"]()
    length = 14 if near else 1536
    trees = [(2, 4, 1), (3, 2, 2)] if near else [(226, 317, 225), (330, 109, 329)]
    routes, answers = {}, {}
    observed = {}
    for (key, serial, one, parallel, two), (label, command) in zip(
            rows, D["commands"](near), strict=True):
        assert key == label
        i, j, door = key
        books, live = F["unpack"](serial), F["unpack"](parallel)
        assert set(excluded).isdisjoint(books.keys() | live.keys())
        p, q = N["serial_paths"](O, *key, books, links, hand,
                                 setup=lambda u, i, j, d, base: base | command)
        assert routes.setdefault("reference", p) == p
        assert counts(p) == (length-3, 1, 0)
        name = ("loop", i) if door == 2 else ("tree", j)
        assert routes.setdefault(name, q) == q
        assert q[1:3] == [4471, D["SWITCH"]]
        observed[name] = counts(q)
        assert observed[name] == ((length-5+4*i, 1, 0) if door == 2 else trees[j])
        assert len(q)-1 == (length-2+4*i if door == 2 else length)

        # Verify the forecast through the first intake, then read the
        # settled answer independently of any inference from route lengths.
        F["compare"](links, [O], p, q, live, reverse)
        for raw, book in ((one, books[O]), (two, live[O])):
            codes = bytes(8-v if reverse and v >= 3 else v for v in bytes.fromhex(raw))
            assert len(codes) == 4 and len(book) in (3, 4) and codes.startswith(book)
        result = N["read_four"](bytes.fromhex(two), (4427, 4471),
                                sorted(links[O], reverse=reverse))
        assert result == (1-2*i if door == 2 else 0)
        answers[i, j, door] = result

    # In increasing cost order the answers are +1, 0, -1.
    for j in range(2):
        assert answers[0, j, 2] > answers[0, j, 0]
        assert answers[1, j, 0] > answers[1, j, 2]
    low, high = (observed["loop", i] for i in range(2))
    assert high == (low[0]+4, *low[1:])
    # Charge j+x_j for a station receiving j times, with x_1 = 0.
    # Each returned row (a,b) gives |a*x_2+b*x_3+delay| < 2.
    return [(observed["tree", j][1]-low[1], observed["tree", j][2]) for j in range(2)]


def check():
    constraints = []
    for near, source in ((False, ("ring", LONG)), (True, ("near", SHORT))):
        normal, flipped = F["read"](*source)
        rows = panel(near, False, normal)
        assert rows == panel(near, True, flipped)
        constraints.extend(rows)

    (a, b), (c, d) = constraints[:2]
    det = a*d-b*c
    assert det > 0
    # Invert the two long comparisons with zero switch delay.
    bounds = (Q(2*(b+d), det), Q(2*(a+c), det))
    # With one common extra price per repeat, x_3 = 2*x_2.
    excess = [u+2*v for u, v in constraints]
    assert excess == [766, 766, 5, 5]
    fixed = Q(2, max(excess))
    free = Q(4, max(excess)-min(excess))
    for sign in (-1, 1):
        # The best common delay centres the two extreme residuals.
        delay = -sign * free * Q(max(excess)+min(excess), 2)
        assert {k*sign*free + delay for k in excess} == {-2, 2}
    return bounds, fixed, free


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Open error limits for station prices and the repeat price", check())

"""What still follows if coming in at another door changes the reading?"""
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "timing.py"))
turns = T["turns"]
combine = T["combine"]


def delay(h, a, b):
    """Arrival correction at h for a relative to b. Initially free per pair."""
    assert a != b
    return {(-2, h, min(a, b), max(a, b)): 1 if a < b else -1}


def equation(a, b):
    return combine((1, T["difference"](a, b)), (1, delay(a[-1], a[-2], b[-2])))


def certificate(pairs, x, y):
    """Check the integer witness independently of the echelon calculation."""
    den, weights = json.loads((HERE / "weights.json").read_text())
    rows = [T["difference"](*p) for p in sorted(pairs)]
    assert den > 0 and all(0 <= int(k) < len(rows) for k in weights)
    total = combine(*[(n, rows[int(k)]) for k, n in weights.items()])
    assert total == combine((den, x), (-6*den, y))
    assert 100*sum(map(abs, weights.values())) < 9928*den


def examples(pairs, x, y):
    """Two assignments approach the lower and upper bounds on raw X/Y."""
    for sign in (-1, 1):
        def offset(a, b):
            return 999*sign*{44: 1, 96: -1, 98: 1}.get(a, 0) if b == 69 else 0

        def value(key):
            if key[0] == -1:
                _, h, a, b = key
                return offset(h, a) - offset(h, b)
            if key[0] == -2:
                _, h, a, b = key
                return offset(b, h) - offset(a, h)
            a, b, c = key
            duration = 1000 + offset(b, c) - offset(a, b)
            assert duration > 0
            return duration

        def price(row):
            return sum(value(key)*n for key, n in row.items())

        assert all(price(equation(*p)) == 0 for p in pairs)
        assert price(x) == 36000-1998*sign and price(y) == 6000+1998*sign


def audit(pairs, loops, x, y):
    certificate(pairs, x, y)
    examples(pairs, x, y)
    basis = T["span"](pairs, equation)
    assert len(basis) == 495

    def follows(*terms):
        assert not T["reduce_row"](combine(*terms), basis)

    def back(u, v):
        return turns([u, 69, v, 69])

    unit = back(96, 96)  # Two positive turns.
    follows((1, x), (1, back(96, 44)), (-19, unit))
    follows((1, x), (-1, back(44, 96)), (-17, unit))
    follows((1, y), (1, back(98, 96)), (-4, unit))
    follows((1, y), (-1, back(96, 98)), (-2, unit))
    for h, a, b, c in ((69, 44, 96, 98), (46, 27, 31, 71), (215, 170, 260, 264)):
        follows((1, delay(h, a, b)), (1, delay(h, b, c)), (-1, delay(h, a, c)))

    # Interpret these same pair differences as corrections for isolated arrivals.
    follows((1, x), (-1, delay(69, 44, 96)), (-18, unit))
    follows((1, y), (-1, delay(69, 96, 98)), (-3, unit))
    for path in loops.values():
        assert path[-2] == 27
        follows((2, turns([31]+path)), (-2, delay(46, 31, 27)), (1-len(path), unit))

    # The intervals at 215 all start and end on the same pair of doors.
    spans = {}
    for u, length in ((143, 14), (174, 12), (178, 18), (225, 18), (219, 4), (264, 2), (319, 2)):
        p = loops[u]
        i, j, k = [pos for pos, v in enumerate(p) if v == 215]
        assert [p[pos-1] for pos in (i, j, k)] == [170, 260, 264]
        assert k-j == length
        spans[u] = turns(p[j-1:k+1])
        follows((2, spans[u]), (-2, delay(215, 260, 264)), (-length, unit))
    # Equal prices outside 215's interval would transfer equal totals to it.
    for u in (143, 174, 225):
        assert combine((1, turns([31]+loops[178])), (-1, spans[178]),
                       (-1, turns([31]+loops[u])), (1, spans[u])) == {}
    follows((1, spans[178]), (-1, spans[174]), (-3, unit))
    print("Fixed endpoint doors at 215. Buyer 178 exceeds 174 by three double turns.")

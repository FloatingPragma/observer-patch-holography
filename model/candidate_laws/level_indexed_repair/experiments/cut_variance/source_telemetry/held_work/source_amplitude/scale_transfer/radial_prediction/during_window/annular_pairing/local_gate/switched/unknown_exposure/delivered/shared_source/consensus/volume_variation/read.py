"""Count distinct joint reports and check the two-sided exposure experiment."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
previous = run_path(str(HERE.parent / "read.py"))
RARE = frozenset((0, 1, 4, 5))
UNIFORM = [Q(1, 16)] * 16
# An additive change in exposures, identical on both timing arms.
DIRECTION = [Q(1, 4) if m in RARE else Q(-1, 12) for m in range(16)]


def blocks(labels):
    groups = defaultdict(list)
    for mask, label in enumerate(labels):
        groups[label].append(mask)
    return list(groups.values())


def menu(arm, scheme, events, native):
    rows = [events[arm][i] for i in range(16)]
    if scheme == "full":
        left, right = (native[arm][str(h)] for h in (4, 43))
    elif scheme == "dated":
        left, right = ([row[h] for row in rows] for h in (0, 1))
    else:
        left, right = ([tuple((row[h], row[2 + h])) for row in rows] for h in (0, 1))
    cells = previous["partition"](left, right)
    pairs = blocks(zip(left, right, strict=True))
    fibres = [sum(set(pair) <= set(cell) for pair in pairs) for cell in cells]
    assert sum(fibres) == len(pairs) and set(cells[0]) == RARE
    return cells, pairs, fibres


def log_coordinates(value):
    """Exact coefficients of log 2 and log 3 for the ratios in this experiment."""
    a, b = value.numerator, value.denominator
    assert a > 0 and b > 0
    result = []
    for prime in (2, 3):
        exponent = 0
        while a % prime == 0:
            exponent += 1
            a //= prime
        while b % prime == 0:
            exponent -= 1
            b //= prime
        result.append(exponent)
    assert a == b == 1
    return result


def read_stock(cells, fibres, weights):
    entropy = [Q(), Q()]
    openness = [Q(), Q()]
    full = True
    for cell, count in zip(cells, fibres, strict=True):
        prob = sum(weights[m] for m in cell)
        change = sum(DIRECTION[m] for m in cell)
        full &= prob == Q(count, sum(fibres))
        for j, coeff in enumerate(log_coordinates(prob)):
            entropy[j] -= change * coeff
        for j, coeff in enumerate(log_coordinates(Q(count))):
            openness[j] += change * coeff
    return full, tuple(entropy), tuple(openness)


def volume_control(cells):
    # Fully readable candidate values on the four shared outcomes. The
    # assignments exemplify volume reconstructions; no proper ruler is supplied.
    assert [len(group) for group in cells] == [4] * 4
    v = {
        i: value for cell, value in zip(cells, (2, 1, 2, 3), strict=True) for i in cell
    }
    d_mean = sum(DIRECTION[i] * v[i] for i in range(16))
    d_square = sum(DIRECTION[i] * v[i] ** 2 for i in range(16))
    assert d_mean == 0 and d_square == Q(-2, 3)
    # One square unit of area in every preparation. Its pooled area/volume
    # ratio is constant, although the mean of its per-ball densities varies.
    d_inverse = sum(DIRECTION[i] / v[i] for i in range(16))
    assert d_inverse == Q(-1, 9)
    rare = Counter(v[i] for i in RARE)
    ordinary = Counter(v[i] for i in v if i not in RARE)
    assert rare == {2: 4} and ordinary == {1: 4, 2: 4, 3: 4}
    # Under the original equal exposure, V splits the common cells into
    # groups of 4,8,4. Conditional mixing exactly cancels the pooled slope.
    cells_v = blocks(v[i] for i in range(16))
    _, dh_volume, _ = read_stock(cells_v, [len(c) for c in cells_v], UNIFORM)
    assert dh_volume == (Q(-2, 3), 0)


def main():
    source = json.loads((HERE / "joint.json").read_text())
    events = previous["events"]()
    checked = {}
    for arm in ("baseline", "annulus"):
        checked[arm] = {}
        for scheme in ("dated", "indexed", "full"):
            cells, pairs, fibres = menu(arm, scheme, events, source)
            checked[arm][scheme] = (cells, pairs, fibres)
            full, ds, dk = read_stock(cells, fibres, UNIFORM)
            print(
                arm,
                scheme,
                "joint counts",
                fibres,
                "filled",
                full,
                "d(S+K) coefficients",
                [str(x + y) for x, y in zip(ds, dk, strict=True)],
            )
            # With an extra observer recording the entire placement label,
            # all 16 joint outcomes would become distinct. This control
            # changes the completion menu while preserving the shared register.
            enlarged = read_stock(cells, list(map(len, cells)), UNIFORM)
            assert enlarged[0] and all(
                a + b == 0 for a, b in zip(*enlarged[1:], strict=True)
            )
    expected = {
        "baseline": {"dated": [1, 3], "indexed": [2, 4], "full": [2, 6]},
        "annulus": {"dated": [1, 1, 2], "indexed": [2, 1, 2, 1], "full": [2, 1, 3, 2]},
    }
    for arm, schemes in checked.items():
        assert {scheme: data[2] for scheme, data in schemes.items()} == expected[arm]
    cells, pairs, fibres = checked["annulus"]["full"]
    assert pairs == checked["baseline"]["full"][1] and len(pairs) == 8
    assert sorted(map(len, pairs)) == [1, 1, 2, 2, 2, 2, 2, 4]
    # Before either arm runs, choose each distinct joint outcome with equal
    # exposure. Split each outcome's exposure evenly across its matching masks.
    equal_pairs = [
        Q(1, len(pairs) * len(part)) for i in range(16) for part in pairs if i in part
    ]
    assert len(equal_pairs) == 16 and sum(equal_pairs) == 1
    assert all(sum(equal_pairs[i] for i in part) == Q(1, 8) for part in pairs)
    assert sum(equal_pairs[i] for i in RARE) == Q(1, 4)
    for arm in checked:
        cs, _, ds = checked[arm]["full"]
        full, entropy, openness = read_stock(cs, ds, equal_pairs)
        assert full and all(a + b == 0 for a, b in zip(entropy, openness, strict=True))
        want = (0, 1) if arm == "baseline" else (Q(-2, 3), Q(1, 3))
        assert entropy == want
    for shift in (Q(-1, 8), Q(0), Q(1, 8)):
        counts = [
            96 * (p + shift * t) for p, t in zip(equal_pairs, DIRECTION, strict=True)
        ]
        assert all(n.denominator == 1 and n > 0 for n in counts) and sum(counts) == 96
        assert sum(counts[i] for i in RARE) == 96 * (Q(1, 4) + shift)
    volume_control(cells)
    print("One common count-once reference and three 96-opening cohorts verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required")
    main()

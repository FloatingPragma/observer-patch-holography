"""Public Fold interface. Frozen settings, exposed pulse feedback only.

An iterative real chart calculation for one- and two-tip questions. The
temporary table is a cache of comparisons computed from the earlier signs.
"""

from fractions import Fraction as Q
from itertools import product
from math import prod
from .law import X, Z, key, compete, scale, dot, replace, publish, rechart, ports, read
from .instrument import P, calibration

# Each pair gives two tests with the same or opposite reading after a
# certain sign. Other transverse terms have zero conditional contrast.
ONE = (((0,), (3,), 1),)
TWO = (
    ((0, 0), (3, 3), 1),
    ((3, 0), (0, 3), 1),
    ((1, 1), (2, 2), -1),
    ((1, 2), (2, 1), 1),
)


def initial(tips):
    return {
        w: prod(tips[i][j - 1] for i, j in enumerate(w) if j)
        for w in product(range(4), repeat=len(tips))
    }


def turn(table, i, d):
    """Self-inverse proper change of axes taking Z to d."""
    if d == Z:
        return table
    normal = tuple(a + b for a, b in zip(Z, d, strict=True))
    if not any(normal):
        normal = X
    out = table.copy()
    c = Q(2, dot(normal, normal))
    for w in table:
        if w[i]:
            continue
        labels = [replace(w, i, k) for k in (1, 2, 3)]
        p = dot(normal, [table[k] for k in labels]) * c
        for k, a in zip(labels, normal, strict=True):
            out[k] = a * p - table[k]
    return out


def selected(q):
    return tuple(i for i, d in enumerate(q) if d is not None)


def after(table, q, sign):
    """Preserve the unread totals in each admissible pair. Return one branch."""
    which = selected(q)
    assert len(which) in (1, 2) and sign in (-1, 1)
    for i in which:
        table = turn(table, i, q[i])
    out = dict.fromkeys(table, 0)
    for base in table:
        if any(base[i] for i in which):
            continue
        for a, b, k in ONE if len(which) == 1 else TWO:
            left = right = base
            for i, x, y in zip(which, a, b, strict=True):
                left = replace(left, i, x)
                right = replace(right, i, y)
            # If the two masses add to U and their signed difference is V
            # this is the unique split, up to a common factor of two.
            out[left] = table[left] + k * sign * table[right]
            out[right] = k * sign * out[left]
    norm = out[(0,) * len(q)]
    assert norm > 0
    out = {w: Q(v, norm) if v else 0 for w, v in out.items()}
    for i in reversed(which):
        out = turn(out, i, q[i])
    return out


def vector(table, q):
    first, *rest = selected(q)
    base = (0,) * len(q)
    if not rest:
        return tuple(table[replace(base, first, j)] for j in (1, 2, 3))
    (second,) = rest
    return tuple(
        dot(
            q[second],
            tuple(
                table[replace(replace(base, first, j), second, k)] for k in (1, 2, 3)
            ),
        )
        for j in (1, 2, 3)
    )


def register(tips, script):
    """Each entry is (earlier indices, choices) with minus first, plus last."""

    def check(d):
        if (
            type(d) is not tuple
            or len(d) != 3
            or any(type(a) not in (int, Q) for a in d)
            or dot(d, d) != 1
        ):
            raise ValueError("Expected a rational unit direction")

    for d in tips:
        check(d)
    frozen = []
    for step, (indices, choices) in enumerate(script):
        indices = tuple(indices)
        choices = tuple(tuple(q) for q in choices)
        if any(type(i) is not int or i < 0 or i >= step for i in indices) or len(
            choices
        ) != 2 ** len(indices):
            raise ValueError("Settings may depend only on earlier pulse signs")
        for q in choices:
            if len(q) != len(tips) or len(selected(q)) not in (1, 2):
                raise ValueError("Expected a one- or two-input question")
            for i in selected(q):
                check(q[i])
        frozen.append((indices, choices))
    return tuple(frozen)


def play(geo, seed, tips, script, reverse=False, setting=P):
    """Return only registered settings and public journals. No trial feedback."""
    tips = tuple(tips)
    plan = register(tips, script)
    cal = calibration()
    signs = []
    result = []
    table = initial(tips)
    for step, (indices, choices) in enumerate(plan):
        choice = 0
        for i in indices:
            choice = 2 * choice + int(signs[i] > 0)
        q = choices[choice]
        r = vector(table, q)
        assert dot(r, r) <= 1
        offer, _ = compete((seed, key, step), r, q[selected(q)[0]], reverse)
        v = scale(offer, (1,) + (0,) * 11)
        signals, hist = publish(geo.mesh, {key: (v, v)}, setting, reverse)
        if not signals:
            assert not any(hist.values())
            break
        owners, words = signals[key]
        assert owners == geo.desk[key]
        values = tuple(
            rechart(w, geo.mesh[2][i, key[0]], ports)
            for i, w in zip(owners, words, strict=True)
        )
        assert values[0] == values[1] and all(
            read(book) == {key: values} for book in hist.values()
        )
        slot, answer = cal[values[0]]
        assert slot == 0 and answer == offer
        signs.append(answer)
        result.append((q, hist))
        table = after(table, q, answer)
    return tuple(result)

"""An equal mixture with the changed detector matches an intervening sharp question."""

from itertools import product

from ..janus import network
from . import menu
from .exact import Q

WORD = (0, 4, 8, 1, 5, 9, 0)
AXIS = 4


def change(rows, i):
    """Apply the comparison directly to each of the six switch currents."""
    k = menu.AXES.index(i)
    return tuple(
        menu.Outlet(
            r.tag,
            r.load,
            tuple(
                2 * menu.dot(i, j) * r.flow[k] - d
                for j, d in zip(menu.AXES, r.flow, strict=True)
            ),
        )
        for r in rows
    )


def setting(word):
    rows = menu.joint().outlets
    for i in word:
        rows = change(rows, i)
    return menu.compile_menu(rows)


def intervening(values, i):
    """Group over both outcomes of a sharp Janus question on the same input."""
    a, b = values[i], values[network.opp[i]]
    return tuple(
        ((1 + menu.dot(p, i)) * a + (1 - menu.dot(p, i)) * b) / 2 for p in network.ports
    )


def transform(values, i):
    return tuple(2 * u - v for u, v in zip(intervening(values, i), values, strict=True))


def failure(values, depth):
    """Find a short observable contradiction without checking a vector norm."""
    for size in range(1, depth + 1):
        for word in product(menu.AXES, repeat=size):
            row = values
            for i in word:
                row = transform(row, i)
            for p, v in enumerate(row):
                if v < 0 or v > 1:
                    return [list(word), p, v.coefficients()]
    raise ValueError("No failure found in search")


def failures():
    from .proof import extreme, probabilities

    extra = menu.compile_menu(extreme(), all_turns=False)
    return dict(
        even=failure([Q(int(p in (0, network.opp[0]))) for p in network.ports], 2),
        sign=failure([Q(int(network.side(p, 0) > 0)) for p in network.ports], 2),
        transverse=failure([probabilities(extra, p)[0] for p in network.ports], 3),
    )

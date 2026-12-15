"""At holder 290 compare the exposure of two routes with a single middle wait."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import mechanical_wall as wall, one_visit, pair_ruler

OUT = Path(__file__).with_suffix(".json")
UNIT = 6144


def launches():
    for label, z in one_visit.tables():
        if label != "unmoved_marker_at_288":
            yield label, z
    for label, sign in (("plus", 1), ("minus", -1)):
        z = np.zeros((729, 1), complex)
        z[[81, 9], 0] = np.array([1, sign * 1j]) / np.sqrt(2)
        yield label, z
    for word in ("112311", "111111"):
        z = np.zeros((729, 1), complex)
        z[sum((int(c) - 1) * 3**i for i, c in enumerate(reversed(word)))] = 1
        yield word, z

    def determinant(i, j, k):
        x, y, z = wall.WORDS[[i, j, k]]
        return (y - x) * (z - x) * (z - y) // 2

    x = determinant(0, 1, 4) * determinant(2, 3, 5) - determinant(
        0, 2, 3
    ) * determinant(1, 4, 5)
    yield "singlet", x[:, None] / np.sqrt(48)


def match(z, left, right):
    return (wall.WORDS[left] == wall.WORDS[right]) @ wall.terminal(z)


def sequence(z, a, cross):
    """Keep the five slots, including the unused slot on the reference run."""
    raw = []
    for edge in (a, a, 3 - a if cross else None, a, a):
        if edge is None:
            raw.append(None)
        else:
            raw.append(match(z, edge, edge + 1))
            z = wall.turn(z, (edge,))
    return raw, z


def price(raw):
    return sum(1 - 2 * f for f in raw if f is not None)


def frame(z, a):
    b = 3 - a
    initial = match(z, a, a + 1)
    ordered = match(wall.turn(z, (a,)), b, b + 1)
    active = 1 - 2 * initial
    q = active + 2 * (1 - 2 * ordered)
    return active, q


def pack(x):
    if x is None:
        return None
    if isinstance(x, (list, tuple)):
        return [pack(v) for v in x]
    k = round(UNIT * float(x))
    assert abs(x - k / UNIT) < 1e-12
    return k


def read(z):
    # All prefixes are measured on fresh copies. No earlier detection on a given path.
    results = []
    for edge in (1, 2):
        held, x = sequence(z, edge, False)
        route, y = sequence(z, edge, True)
        assert np.linalg.norm(x - z) < 1e-13
        difference = price(route) - price(held)
        d, q = frame(z, edge)
        upcoming = wall.A if edge == 1 else wall.B
        _, later = frame(wall.turn(z, upcoming), 3 - edge)
        pressure = (q + later) / 2 - 2 * d
        assert abs(difference + 2 * d - q) < 1e-13
        results.append(
            dict(
                held=pack(held),
                route=pack(route),
                excess=pack(difference),
                active=pack(d),
                q=pack(q),
                later=pack(later),
                pressure=pack(pressure),
            )
        )
    separated = match(z, 1, 3)
    assert (
        abs((1 - 2 * separated) * UNIT - sum(t["excess"] for t in results) / 2) < 1e-8
    )
    return dict(
        routes=results,
        separated_match=pack(separated),
        restored_Q_A=pack([wall.score(z), wall.score(y)]),
    )


def report():
    receipt = pair_ruler.OUT.read_bytes()
    chart = json.loads(receipt)["chart"]
    assert chart["holders"] == [288, 291, 290, 481, 483, 480]
    return dict(
        chart=chart,
        impulse_sha256=sha256(receipt).hexdigest(),
        denominator=UNIT,
        fields="All trial values are numerators. Routes start on 12, then 23 respectively. Held and route entries are match probabilities. Null means wait. Restored Q uses A before and after.",
        trials={name: read(z) for name, z in launches()},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

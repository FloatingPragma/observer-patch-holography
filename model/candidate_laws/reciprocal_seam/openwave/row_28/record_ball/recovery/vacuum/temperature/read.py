"""One parked preparation and two field readings on observer 0's home seam."""

from fractions import Fraction as Q
import json
from pathlib import Path

from mpmath import iv

from .....passive_field import measure as passive
from .....light_area.collective import pilot

HERE = Path(__file__).resolve().parent
routes = passive.routes
HOME = routes.HOME
EDGE = (1597151113, HOME)


def path(col):
    """Direct swap, then undo that transposition on the complementary arc."""
    unused = set(col) - {EDGE}
    arc = []
    current = EDGE[0]
    while unused:
        (e,) = [e for e in unused if current in e]
        unused.remove(e)
        arc.append(e)
        current = sum(e) - current
    assert current == EDGE[1] and len(arc) == 5
    return [EDGE] + arc + arc[-2::-1]


def wind(col, labels, field):
    before, blank = labels.copy(), field.copy()
    word = path(col)
    for a, b in word:
        routes.apply(labels, field, a, b)
    assert labels == before
    delta = {e: field[e] - blank[e] for e in col}
    assert delta == {e: -3 * col[EDGE] * s for e, s in col.items()}
    return word


def source(cols, labels, field):
    before, blank = labels.copy(), field.copy()
    words = [wind(cols[j], labels, field) for j in (1, 2)]
    assert labels == before
    launch = {
        e: x - blank[e] for e, x in field.items() if x != blank[e] and e[0] < e[1]
    }
    for word in words[::-1]:
        for a, b in word[::-1]:
            routes.apply(labels, field, a, b)
    assert labels == before and field == blank
    assert launch[EDGE] == -6
    return words, launch


def moments(cols, n, launch):
    assert n[1:3] == [6, 6] and cols[1][EDGE] == 1 and cols[2][EDGE] == -1
    assert all(sum(int(e in col) for col in cols) == 2 for e in launch)
    d = {e: Q(v, -3) for e, v in launch.items()}
    assert d == {
        e: cols[1].get(e, 0) - cols[2].get(e, 0) for e in set(cols[1]) | set(cols[2])
    }
    hits = [sum(d.get(e, 0) * v for e, v in col.items()) for col in cols]
    mu = sum(x * x for x in d.values()) / 2
    second = sum(Q(3, a) * g * g for a, g in zip(n, hits, strict=True))
    panel = [[i, int(g), n[i]] for i, g in enumerate(hits) if g]
    assert (mu, second) == (7, Q(1517, 30))
    return mu, second, panel


def phase(x, y, mu, var):
    assert x == 1 - mu / 9 and y == 1 - mu / 3 + (mu**2 + var) / 81
    a, b = (1 + x) / 2, (x - 1) / 2
    ratio = (1 - a * a) / (b * b)
    missing = 1 - ((x + y) / 2) ** 2 - ratio * ((y - x) / 2) ** 2
    other = x * x + x - 1
    assert y - other == var / 81 and missing == (1 - y) * (y - other) / (1 - x) > Q(
        ".0425"
    )
    error = Q(1, 200)
    assert y - error > (x + error) ** 2 + x + error - 1 and y + error < 1
    # Lower relative excess of the initial kick in the true c5 ellipse.
    excess = (1 - a * a) * 4 * var / (27 * (36 - mu))
    assert excess > Q(".005")
    return dict(
        first_response=str(x),
        second_response=str(y),
        ratio=str(ratio),
        second_options=["1", str(other)],
        missing_squared_radius=str(missing),
        normalized_error=str(error),
        first_excess_lower=str(excess),
    )


def temperature(x, var):
    def box(z):
        return iv.mpf(z.numerator) / z.denominator

    old = iv.dps
    try:
        iv.dps = 42
        purity_bound = iv.sqrt(1 + box(var) / 576)
        gap = iv.ln((purity_bound + 1) / (purity_bound - 1))
        cosine = (1 + box(x)) / 2
        smallest = iv.atan2(iv.sqrt(1 - cosine**2), cosine)
        assert gap.b < iv.mpf("7.295").a and smallest.a > iv.mpf("0.91333").b
        assert (gap / smallest).b < iv.mpf("7.988").a
        predicted = iv.sqrt(20 * 4**202 * iv.pi * iv.mpf("1.6309682414"))
        assert (predicted * smallest / gap).a > iv.mpf("8.14e60").b
        return dict(
            first_modular_gap_upper=7.295,
            first_phase_lower=0.91333,
            conditional_beta_per_interval_upper=7.988,
            nominal_interval_in_planck_times_lower="8.14e60",
        )
    finally:
        iv.dps = old


def read():
    cap = passive.record()
    assert cap == json.loads((passive.HERE / "record.json").read_bytes())
    graph, labels, field, _, _ = routes.check(routes.deposited(), 2026120202)
    cols, n, _ = routes.survey.restore()
    assert HOME in graph[EDGE[0]]
    assert [labels[x] for x in EDGE] == [4, 6]
    words, launch = source(cols, labels, field)
    mu, sec, panel = moments(cols, n, launch)
    var = sec - mu**2
    responses = [launch[EDGE]] + [x[EDGE] for x in pilot.direct(cols, n, launch, 2)]
    x, y = [Q(v, responses[0]) for v in responses[1:]]
    return dict(
        release=cap["release"],
        manifests=cap["manifests"],
        ports_sha256=cap["ports_sha256"],
        panel_sha256=routes.digest(routes.PANEL),
        phase_clock=HOME,
        home_seam=list(EDGE),
        face_words=[[list(e) for e in word] for word in words],
        contacts=panel,
        first_moment=str(mu),
        variance=str(var),
        electric_change_at_hand=list(map(str, responses)),
        electric_change_at_observer_0=list(map(str, (-v for v in responses))),
        phase_test=phase(x, y, mu, var),
        temperature_test=temperature(x, var),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Require audit assertions")
    print(json.dumps(read(), indent=2))

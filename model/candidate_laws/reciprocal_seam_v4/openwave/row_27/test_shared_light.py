"""Local conservation without face labels and independent signed full-port steps."""

from fractions import Fraction as Q
import json
from itertools import product

from . import shared_light as s

F = s.f
READ = F.cached(json.loads(F.OUT.read_bytes())["ports"])


def test_two_distinct_monitors():
    assert json.loads(json.dumps(s.report(), default=str)) == json.loads(
        s.OUT.read_bytes()
    )
    assert READ(F.G)[3] == (s.H, True) and READ(F.G)[1] == (s.I_HOME, True)
    assert set(k for k, (_, on) in READ(s.I_HOME).items() if on) == {2, 8}
    assert READ(F.G)[10] == (F.FORK[3], True)
    # At G the D bridge carries zero change by leaf removal.
    gone = set()
    for i in (0, 5, 1, 2, 4, 3):
        x = F.FORK[i]
        live = {b for b, on in READ(x).values() if on}
        assert len(live - gone) == 1
        gone.add(x)
    for h2, h8 in product(range(-2, 3), repeat=2):
        h0 = -h2 - h8
        g3 = -h0
        g1 = -g3
        i2 = -g1
        i8 = -i2
        assert h2 + h8 + i8 == 0


def evolve(source, extra):
    # Complete the known principal block by a common or separate external face.
    _, areas, _, incidence = F.chart(READ)
    areas.append(7)
    edges = []
    for row in incidence.values():
        if not any(row):
            continue
        indices = [i for i, w in enumerate(row) if w]
        if len(indices) == 1:
            if extra:
                areas.append(3)
            indices.append(len(areas) - 1)
        edges.append(indices)
    # F, hexagon, X, Y active, U idle at launch. Unknown outer faces do
    # not affect the F and hexagon potentials before the third step.
    flux = list(map(Q, source)) + [Q(0)] * (len(areas) - 4)
    potential = [Q(0)] * len(areas)
    trace = []
    for _ in range(2):
        for i, j in edges:
            shift = (potential[i] - potential[j]) / 3
            flux[i] -= shift
            flux[j] += shift
        assert sum(flux) == 0
        potential = [
            x + y / (3 * a) for x, y, a in zip(potential, flux, areas, strict=True)
        ]
        trace.append(potential)
    return trace


def test_predictions():
    record = s.report()
    for extra in (False, True):
        for code in (-1, 1):
            arms = ([1, -1, 0, 0], [0, -1, 0, 1], [0] * 4)
            for arm, key in zip(
                arms,
                ["first", "alternative_P_first", "through_bridge_first"],
                strict=True,
            ):
                first, second = evolve([code * x for x in arm], extra)
                # U has the same first potential, zero, in either completion.
                f, h = first[:2]
                assert [-h, f, h - f] == [code * x for x in record[key]]
                if key == "first":
                    assert first[1] - first[0] == code * record["predicted_I_first"]
                    assert second[1] - second[0] == code * record["predicted_I_second"]
                    assert (second[1] - second[0]) / (h - f) == Q(403, 306)
    assert record["first"][0] == record["alternative_P_first"][0]
    assert record["first"][1:] == [Q(1, 48), -Q(17, 48)]


def test_tag_and_record_swap():
    plan = s.report()["conditional_gaussian"]
    assert plan["two_reader_word_error_bound"] < 0.000761
    assert plan["independent_same_code_pass_bound"] < 6e-11
    assert 13 * Q(1, 3) - Q(1, 24) > 4
    # Distinct analog samples at identical tag. Swapping I's report alone
    # preserves sign agreement. At every admissible rounding the sum detects it.
    for sign in (-1, 1):
        for errors in product([Q(-1, 24), Q(1, 24)], repeat=3):
            noise = [1, -1, 0]
            values = [
                13 * sign * x + r + e
                for x, r, e in zip(s.report()["first"], noise, errors, strict=True)
            ]
            assert values[0] * sign > 0 > values[2] * sign
            assert abs(sum(values)) <= Q(1, 8)
            values[2] += 1
            assert values[2] * sign < 0 and abs(sum(values)) > Q(1, 8)

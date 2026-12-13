"""Check the one-load transfer from cut sums, native columns and exchange projectors."""

from fractions import Fraction as F
from itertools import product
import json

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS,
    ElectricField,
    repair_terms,
    swap_term,
)
from . import measure as m

DATA = json.loads(m.OUT.read_bytes())
CASES = DATA["trials"]


def test_replay_and_primary_weights():
    assert m.run() == DATA
    terms = repair_terms(6, 0)
    assert len(terms) == 4
    for key, case in CASES.items():
        count = 1 if key == "double" else 2
        prob = F(0)
        for selected in product(terms, repeat=count):
            if all((a.left, a.right, a.flux) == (5, 4, 0) for a in selected):
                assert all(2 * a.amplitude == -1 for a in selected)
                prob += F(1, 4**count)
        assert prob == F(case["keep"]) == F(1, 2**count)


def labels(cut):
    w = dict(zip(m.A + m.B, sum(cut["stocks"], []), strict=True))
    w.update({p: v for (_, p), v in zip(m.PARK, cut["parked"], strict=True)})
    return w


def test_signed_delivery_and_release():
    for key, case in CASES.items():
        start, end = case["before"], case["after"]
        w = labels(start)
        field = ElectricField(
            m.EDGES,
            dict(zip(m.EDGES, [1, -2, -1, 0, 1, 1] * 2 + [0] * 3, strict=True)),
            faces=m.ring.FACES,
        )
        assert all(field.enclosed([i]) == CHARGE_THIRDS[a] for i, a in w.items())
        for (x, y), d in zip(DATA["route"], case["signed_writes"], strict=True):
            t = swap_term(w[x], w[y], field.read(x, y))
            assert t.flux - t.prior_flux == d
            field.apply_term(x, y, t)
            w[x], w[y] = t.left, t.right
            assert all(field.enclosed([i]) == CHARGE_THIRDS[a] for i, a in w.items())
        assert w == labels(end)
        assert start["charge_thirds"] == [0, 0]
        assert (
            [field.enclosed(f) for f in m.ring.FACES] == end["charge_thirds"] == [3, -3]
        )
        movement = {"double": 2, "upper_target": 0}.get(key, 1)
        assert [y - x for x, y in zip(start["loads"], end["loads"], strict=True)] == [
            -movement,
            movement,
        ]
        for cut in (start, end):
            words = labels(cut)
            strict = [
                [x, y] for x, y in m.EDGES if len(repair_terms(words[x], words[y])) > 1
            ]
            assert strict == cut["strict_if_released"]
            assert len(strict) == int(key == "double")
        assert len(repair_terms(w[m.B[5]], w[m.B[0]])) == (4 if key == "double" else 1)


def test_field_from_readings_alone():
    for cut, steady, cost in (
        ("before", (1, 1), F(2, 9)),
        ("after", (-F(3, 2), F(3, 2)), F(19, 72)),
    ):
        e = CASES["UU"][cut]["electric"]
        assert all(case[cut]["electric"] == e for case in CASES.values())
        for trace, a in zip(e["entrance_traces"], steady, strict=True):
            x, y, z = map(F, trace)
            assert (3 * x - 4 * y + 3 * z) / 2 == a
            assert F(2, 9) + F(a * a - 1, 30) == cost
        f = list(map(F, e["initial_means"]))
        gradient, waves = F(0), F(0)
        for i in (0, 6):
            rim = f[i : i + 6]
            avg = sum(rim) / 6
            g = sum((x - avg) ** 2 for x in rim) / 36
            assert g == cost
            gradient += g
            waves += avg**2 / 6
        assert gradient + f[12] ** 2 / 36 == F(e["stationary"])
        assert waves == F(e["radiation"])


def test_contact_and_calibration_obstruction():
    # On a sharp term the expectation of the dressed swap is its diagonal entry.
    def load(t):
        return int(t > 0) + int(t == 6)

    def value(cut, edges):
        w = labels(cut)
        total = F(0)
        for x, y in edges:
            a, b = w[x], w[y]
            term = swap_term(a, b)
            overlap = int((term.left, term.right, term.flux) == (a, b, 0))
            total += 8 * (load(a) - load(b)) ** 2 + F(1 - overlap, 2)
        return total

    for case in CASES.values():
        for edges, k in (
            (m.EDGES[:12], "both_rings"),
            (m.EDGES, "including_bridge_and_parking"),
        ):
            assert value(case["after"], edges) - value(case["before"], edges) == F(
                case[k]
            )
    assert [F(CASES[h]["both_rings"]) for h in ("UV", "VU")] == [F(33, 2), -F(33, 2)]
    assert [F(CASES[h]["including_bridge_and_parking"]) for h in ("UV", "VU")] == [
        F(17, 2),
        -8,
    ]
    # Left/right offsets are -k,+k. Equalizing both changes requires
    # k = half the donor-minus-receiver contrast in each preparation.
    required = []
    for h in ("UU", "VV"):
        x, y = map(F, CASES[h]["ring_changes"])
        required.append((x - y) / 2)
    assert required == [16, -F(1, 2)]

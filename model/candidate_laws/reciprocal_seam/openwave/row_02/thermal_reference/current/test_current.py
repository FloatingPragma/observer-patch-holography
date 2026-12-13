"""Independent cut solve, finite mode overlaps and exterior control."""

from itertools import combinations
import json

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS,
    ElectricField,
    swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.thermal_reference.current import (
    measure as m,
)

REC = json.loads(m.OUT.read_text())
FACES, SITES = REC["faces"], REC["sites"]
RIMS = [list(zip(f, f[1:] + f[:1])) for f in FACES]
EDGES = sorted({tuple(sorted(e)) for rim in RIMS for e in rim})
LOOPS = [[int(e in rim) - int(e[::-1] in rim) for e in EDGES] for rim in RIMS]
CUT = [[int(i == x) - int(i == y) for x, y in EDGES] for i in SITES]
GROUND = sp.Matrix(CUT[:-1] + LOOPS).inv()
TRIALS = REC["trials"]


def gradient(word):
    charges = [CHARGE_THIRDS[i] for i in word]
    assert sum(charges) == 0
    return GROUND * sp.Matrix(charges[:-1] + [0] * 3)


def test_native_records_and_overlaps():
    assert REC == m.run()
    assert REC["run"] == "level202-r7904" and REC["lead"] == 79044661257994
    _, freq, axes = np.linalg.svd(LOOPS, full_matrices=False)
    omega = freq * np.sqrt(1 - freq**2 / 36)
    rotation = np.exp(-2j * np.arcsin(freq / 6))
    signals = {}
    for name, t in TRIALS.items():
        e, f = gradient(t["start"]), gradient(t["end"])
        field = ElectricField(EDGES, dict(zip(EDGES, e)), faces=FACES)
        word = dict(zip(SITES, t["start"]))
        assert field.enclosed(m.A) == 0
        for x, y in t["steps"]:
            term = swap_term(word[x], word[y], field.read(x, y))
            field.apply_term(x, y, term)
            word[x], word[y] = term.left, term.right
        assert list(word.values()) == t["end"] and field.enclosed(m.A) == -3
        r = sp.Matrix([field.read(*edge) for edge in EDGES]) - f
        gap = (f.dot(f) - e.dot(e)) / 36
        assert str(gap) == t["gap"] and str(r.dot(r) / 36) == t["circulating"]
        field.step()
        port = t["port"]
        assert [str(field._magnetic[tuple(face)]) for face in FACES] == port["early"]
        # The late branch is the displaced ground. One step rotates each
        # early coherent displacement, so the Poisson characteristic is exact.
        amps = axes @ np.array(list(r), dtype=float)
        counts = amps**2 / (36 * omega)
        signal = np.exp(-1j * float(gap) / 3 + counts @ (rotation - 1))
        assert abs(signal - complex(2 * port["X"] - 1, 2 * port["Y"] - 1)) < 1e-12
        signals[name] = signal
    assert TRIALS["lower"]["gap"] == TRIALS["colours"]["gap"] == "71/336"
    assert [t["delta_Y"] for t in TRIALS.values()] == ["0", "-5/2", "0", "0"]
    assert abs(signals["lower"] - signals["colours"]) > 0.18


def test_all_exterior_permutations():
    # Hold L at 644. Ignore permutations between the three colour names.
    held = set(SITES) - m.A - {644}
    seen, pairs = {}, []
    for colours in combinations(sorted(held), 3):
        word = dict(zip(SITES, TRIALS["first_supply"]["start"]))
        for x in held:
            word[x] = 1 if x in colours else 4
        e = gradient(word.values())
        word[665], word[644] = word[644], word[665]
        f = gradient(word.values())
        incident = tuple(v for edge, v in zip(EDGES, e) if m.A.intersection(edge))
        gap = (f.dot(f) - e.dot(e)) / 36
        for prev, price in seen.setdefault(incident, []):
            if price != gap:
                pairs.append((len(set(prev) ^ set(colours)), sorted((price, gap))))
        seen[incident].append((colours, gap))
    assert sum(map(len, seen.values())) == 20
    assert pairs == [(6, [sp.Rational(1, 12), sp.Rational(1, 4)])]
    assert REC["matched_receiver_records"] == 12
    assert REC["outside_work_difference"] == "1/6"

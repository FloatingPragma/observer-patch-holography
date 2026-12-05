"""One cell (12 ports, 30 seams, 20 faces): each registered operation against a translated incident word.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/cell_census.py

(a) Material operations, exhaustive. For the registered repair and the registered booked full exchange at each
    of the 60 oriented places, every ordered pair of sharp stocks on its support and every unit translation t of
    the field word (30 seam directions, 20 face directions), under three incident words:
        X(matter, F + t) = X(matter, F) with every term's field word translated by t.
    The same amplitudes, stocks and collars appear in the same order.
(b) The registered face step is linear on words: its action on each of the 50 unit words equals the matrix
    [[1 - h^2 C C^T, h C], [-h C^T, 1]] built here from the incidence alone, forward and inverse.
Writes cell-census.json beside this file. About one minute.
"""
import os
import random
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

from alternatives import H, WEAK_UP, cell_chart, clone, install, op_repair, op_swap, start, sub, word  # noqa: E402
from result_file import CARRIER, LAW, STRICT_WRITE, header, write  # noqa: E402

GENERIC_WORD_SEED = 20261205
chart = cell_chart()
nE, nF = len(chart.edges), len(chart.faces)
C = chart.curl_matrix()
D = chart.divergence_matrix()
assert all(sum(D[p][i] * C[i][j] for i in range(nE)) == 0 for p in chart.ports for j in range(nF))


def matrix_step(E, B, inverse=False):
    """Separate arithmetic for one face step (specification, Electric seams)."""
    E, B = list(E), list(B)
    if not inverse:
        B = [B[j] - H * sum(C[i][j] * E[i] for i in range(nE)) for j in range(nF)]
        E = [E[i] + H * sum(C[i][j] * B[j] for j in range(nF)) for i in range(nE)]
    else:
        E = [E[i] - H * sum(C[i][j] * B[j] for j in range(nF)) for i in range(nE)]
        B = [B[j] + H * sum(C[i][j] * E[i] for i in range(nE)) for j in range(nF)]
    return tuple(E), tuple(B)


def unit_words():
    for i, e in enumerate(chart.edges):
        yield ("seam", i), {e: 1}, None
    for j, f in enumerate(chart.faces):
        yield ("face", j), None, {f: 1}


rng = random.Random(GENERIC_WORD_SEED)


def generic_field():
    """A generic rational incident word on all 30 seams and 20 faces."""
    field = chart.field({e: F(rng.randint(-40, 40), rng.choice((1, 3, 7, 9))) for e in chart.edges})
    install(chart, field, dB={f: F(rng.randint(-40, 40), rng.choice((1, 3, 5, 27))) for f in chart.faces})
    return field


backgrounds = {"blank": chart.field(), "row05_compensator": chart.field({(0, 5): -3}), "generic": generic_field()}

# ---- (b) linearity of the registered face step on all 50 unit words, forward and inverse
step_checks = 0
for name, base in backgrounds.items():
    for inverse in (False, True):
        ref = clone(base)
        ref.step(H, inverse=inverse)
        w_ref = word(chart, ref)
        assert w_ref == matrix_step(*word(chart, base), inverse=inverse), "registered step differs from the matrix"
        for label, dE, dB in unit_words():
            moved = install(chart, clone(base), dE, dB)
            unit = sub(word(chart, moved), word(chart, base))
            moved.step(H, inverse=inverse)
            assert sub(word(chart, moved), w_ref) == matrix_step(*unit, inverse=inverse), (name, label)
            step_checks += 1

# ---- (a) translation of the incident word under the material operations
oriented = [(a, b) for a, b in chart.edges] + [(b, a) for a, b in chart.edges]
material_checks = 0
terms_seen = 0
for name, base in backgrounds.items():
    translated = [(label, install(chart, clone(base), dE, dB)) for label, dE, dB in unit_words()]
    shifts = {label: sub(word(chart, f), word(chart, base)) for label, f in translated}
    for a, b in oriented:
        for left, right in product(range(7), repeat=2):
            stocks = dict.fromkeys(chart.ports, WEAK_UP)
            stocks[a], stocks[b] = left, right
            for op in (op_repair, op_swap):
                ref = op(start(chart, stocks, clone(base)), a, b)
                ref_matter = [(L.amp, L.matter()) for L in ref]
                ref_words = [word(chart, L.field) for L in ref]
                terms_seen += len(ref)
                for label, field in translated:
                    out = op(start(chart, stocks, clone(field)), a, b)
                    assert [(L.amp, L.matter()) for L in out] == ref_matter, (name, a, b, left, right, label)
                    assert all(sub(word(chart, L.field), w) == shifts[label]
                               for L, w in zip(out, ref_words, strict=True)), (name, a, b, left, right, label)
                    material_checks += 1

result = {
    **header([LAW, STRICT_WRITE, CARRIER]),
    "generic_word_seed": GENERIC_WORD_SEED,
    "chart": {"ports": 12, "seams": nE, "faces": nF, "step": str(H)},
    "a_material_operations": {
        "operations": ["strict or quiet repair (repair_terms)", "booked full exchange (swap_term)"],
        "oriented_places": len(oriented), "ordered_stock_pairs": 49,
        "unit_translations": nE + nF, "incident_backgrounds": list(backgrounds),
        "comparisons": material_checks, "terms_per_background": terms_seen // len(backgrounds),
        "result": "same amplitudes, stocks and collars; every field word translated by the same unit word",
    },
    "b_face_step": {
        "comparisons": step_checks, "directions": ["forward", "inverse"],
        "result": "registered step equals the incidence matrix on every unit word; the step is linear on words",
    },
}
print(write("cell-census.json", result), end="")

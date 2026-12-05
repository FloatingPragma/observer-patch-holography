"""One cell, face (0, 1, 7): every short sequence of registered operations under four incident words.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/cell_sequences.py

Every sequence of one to three operations from the alphabet {repair, exchange on the three seams of the face,
face step, inverse face step}, on all 343 sharp stock words of the three ports, under four incident words whose
face value differs (blank, one unit forward, one unit reversed, a generic rational word). The face step acts on
the sharp word of every term and leaves its amplitude unchanged, the declared coherent extension at unit weight.
Compared: the matter records of every term and the pattern of which terms share one field word, which fixes
every reduced matter record. Writes cell-sequences.json beside this file. Two to five minutes.
"""
import os
import random
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

from alternatives import (  # noqa: E402
    H, WEAK_UP, cell_chart, clone, coincidences, install, op_repair, op_step, op_swap, start,
)
from result_file import CARRIER, LAW, STRICT_WRITE, header, write  # noqa: E402

GENERIC_WORD_SEED = 20261205
chart = cell_chart()
rng = random.Random(GENERIC_WORD_SEED)


def generic_field():
    """A generic rational incident word on all 30 seams and 20 faces."""
    field = chart.field({e: F(rng.randint(-40, 40), rng.choice((1, 3, 7, 9))) for e in chart.edges})
    install(chart, field, dB={f: F(rng.randint(-40, 40), rng.choice((1, 3, 5, 27))) for f in chart.faces})
    return field


generic_field()        # the first word of this generator is the generic background of cell_census.py

face = (0, 1, 7)
seams = ((0, 1), (1, 7), (0, 7))
alphabet = ([("repair", s) for s in seams] + [("exchange", s) for s in seams]
            + [("step", None), ("unstep", None)])


def run(sequence, stocks, field):
    state = start(chart, stocks, field)
    for kind, seam in sequence:
        if kind == "repair":
            state = op_repair(state, *seam)
        elif kind == "exchange":
            state = op_swap(state, *seam)
        else:
            state = op_step(state, inverse=kind == "unstep")
    return state


loop = chart.loop_word(face, 3)
incident = {
    "blank": chart.field({(0, 5): -3}),
    "forward": chart.field({(0, 5): -3, **loop}),
    "reverse": chart.field({(0, 5): -3, **{e: -v for e, v in loop.items()}}),
    "generic": generic_field(),
}
for f in incident.values():
    f.step(H)          # one registered step, so the face values are nonzero when the sequence starts
face_values = {k: str(f._magnetic[face]) for k, f in incident.items()}
sequences = [seq for n in (1, 2, 3) for seq in product(alphabet, repeat=n)]
sequence_runs = 0
largest_branching = 1
for sequence in sequences:
    for word3 in product(range(7), repeat=3):
        stocks = dict.fromkeys(chart.ports, WEAK_UP)
        for p, s in zip(face, word3, strict=True):
            stocks[p] = s
        reference = None
        for name, field in incident.items():
            state = run(sequence, stocks, clone(field))
            record = ([(L.amp, L.matter()) for L in state], coincidences(chart, state))
            if reference is None:
                reference = record
                largest_branching = max(largest_branching, len(state))
            else:
                assert record == reference, (sequence, word3, name)
        sequence_runs += 1

result = {
    **header([LAW, STRICT_WRITE, CARRIER]),
    "generic_word_seed": GENERIC_WORD_SEED,
    "chart": {"ports": 12, "seams": len(chart.edges), "faces": len(chart.faces), "step": str(H)},
    "sequences_on_face_0_1_7": {
        "alphabet": [f"{k} {s}" if s else k for k, s in alphabet],
        "sequences_of_length_1_to_3": len(sequences), "sharp_stock_words": 343,
        "incident_fields": list(incident), "face_value_at_start_thirds": face_values,
        "runs_compared": sequence_runs, "largest_number_of_terms": largest_branching,
        "result": "identical matter records and identical coincidence pattern of field words",
    },
}
print(write("cell-sequences.json", result), end="")

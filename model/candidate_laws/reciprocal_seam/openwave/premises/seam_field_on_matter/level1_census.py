"""The complete Level 1 sphere of the registered run (80 owners, 105 enrolled seams) under four incident words.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/level1_census.py

(a) Smallest enrolled closed route: the five-gateway route through owners 1, 18, 28, 66, 25, which contains the
    registered strict seam 25-66 (service rank 8). Every one of the 7^5 = 16,807 sharp stock words on the five
    owners, every route seam in both orientations, repair and exchange, under four incident words whose face
    values differ: the registered terms (stocks, collar, amplitude and written shift) are compared.
(b) The registered primary settlement, replayed service by service in the archived rank order with the
    registered repair, every strict branch kept (4^3 = 64 terms), without a face step and with one face step
    after every service rank (on every term, amplitude unchanged), under the same four incident words. Compared:
    the matter records of every term, the pattern of shared field words, and the part of every seam and face
    reading that the services add to the freely evolved incident word.
(c) The replay with no face step reproduces the archived sharp flux changes of the run.
Writes level1-census.json beside this file.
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
    DOUBLE, H, VACANT, WEAK_DOWN, WEAK_UP, clone, coincidences, install, op_repair, op_step, start, sub, word,
)
from level1_chart import load, smallest_route  # noqa: E402
from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term  # noqa: E402
from result_file import ARCHIVE, LAW, MANIFEST, NATIVE_INPUTS, SEED, STRICT_WRITE, header, write  # noqa: E402

GENERIC_WORD_SEED = 2026120501
L1 = load()
chart, loads, services = L1["chart"], L1["loads"], L1["services"]
route = smallest_route(L1)
assert route == (1, 18, 28, 66, 25)
route_seams = [tuple(sorted(p)) for p in zip(route, route[1:] + route[:1])]
strict = [s for s in services if s["strict"]]
assert [(s["a"], s["b"], s["rank"]) for s in strict] == [(25, 66, 8), (10, 11, 32), (1, 3, 36)]
assert (25, 66) in route_seams

rng = random.Random(GENERIC_WORD_SEED)


def incident_fields():
    loop = chart.loop_word(route, 3)       # one unit e around the route, in thirds
    fields = {
        "blank": chart.field(),
        "forward": chart.field(loop),
        "reverse": chart.field({e: -v for e, v in loop.items()}),
        "generic": install(chart, chart.field({e: F(rng.randint(-40, 40), rng.choice((1, 3, 7, 9)))
                                                for e in chart.edges}),
                           dB={f: F(rng.randint(-40, 40), rng.choice((1, 3, 5, 27))) for f in chart.faces}),
    }
    for f in fields.values():
        f.step(H)                          # one registered step: the face value of the route is nonzero
    return fields


fields = incident_fields()
face_values = {k: str(f._magnetic[route]) for k, f in fields.items()}

# ---- (a) every sharp stock word on the smallest closed route
oriented = route_seams + [(b, a) for a, b in route_seams]
term_calls = 0
for stocks5 in product(range(7), repeat=5):
    held = dict(zip(route, stocks5, strict=True))
    for a, b in oriented:
        reference = None
        for name, field in fields.items():
            flux = field.read(a, b)
            terms = repair_terms(held[a], held[b], flux)
            swap = swap_term(held[a], held[b], flux)
            record = ([(t.left, t.right, t.collar, t.amplitude, t.flux - flux) for t in terms],
                      (swap.left, swap.right, swap.collar, swap.amplitude, swap.flux - flux))
            term_calls += 2
            if reference is None:
                reference = record
            else:
                assert record == reference, (stocks5, a, b, name)

# ---- (b), (c) the registered primary settlement with the electric layer


def sharp_stocks(single):
    """Sharp stock words for the home loads. A single is a five-level stock with a held reference; a quiet
    service is the identity on each of its levels."""
    out = {}
    for owner, load_ in enumerate(loads):
        out[owner] = VACANT if load_ == 0 else DOUBLE if load_ == 2 else single(owner)
    return out


assignments = {
    "singles_upper_weak": lambda o: WEAK_UP,
    "singles_lower_weak": lambda o: WEAK_DOWN,
    "singles_seeded_levels": lambda o: 1 + (o * 2654435761 >> 7) % 5,
}
ranks = sorted({s["rank"] for s in services})


def loads_of(stock):
    return 0 if stock == VACANT else 2 if stock == DOUBLE else 1


def settle(stocks, field, steps):
    state = start(chart, stocks, field)
    for rank in ranks:
        for s in (x for x in services if x["rank"] == rank):
            before = len(state)
            sample = state[0]
            assert (loads_of(sample.stocks[s["a"]]), loads_of(sample.stocks[s["b"]])) == s["loads"], s
            state = op_repair(state, s["a"], s["b"])
            assert (len(state) == 4 * before) == s["strict"], "replay and archive disagree on a strict service"
        if steps:
            state = op_step(state)
    return state


def free(field, steps):
    f = clone(field)
    if steps:
        for _ in ranks:
            f.step(H)
    return f


replays = {}
for label, single in assignments.items():
    stocks = sharp_stocks(single)
    for steps in (False, True):
        reference = None
        for name, field in fields.items():
            state = settle(stocks, clone(field), steps)
            base = word(chart, free(field, steps))
            added = [sub(word(chart, L.field), base) for L in state]      # what the services add to every reading
            record = ([(L.amp, L.matter()) for L in state], coincidences(chart, state), added)
            if reference is None:
                reference = record
                terms = len(state)
            else:
                assert record[0] == reference[0], (label, steps, name, "matter records")
                assert record[1] == reference[1], (label, steps, name, "coincidences")
                assert record[2] == reference[2], (label, steps, name, "added field readings")
        replays[f"{label}, {'one face step per rank' if steps else 'no face step'}"] = terms

# (c) archived sharp flux changes: the blank replay without steps has, for every service, a term whose flux
# change equals the archived shot at both ends.
stocks = sharp_stocks(assignments["singles_upper_weak"])
state = settle(stocks, chart.field(), False)
matched = 0
for s in services:
    a, b = s["a"], s["b"]
    values = {L.field.read(a, b) for L in state}
    assert s["archived_outward"][0] == -s["archived_outward"][1]
    assert s["archived_outward"][0] in values, s
    assert (values == {0}) != s["strict"]
    matched += 1

result = {
    **header([ARCHIVE, MANIFEST, LAW, STRICT_WRITE, NATIVE_INPUTS], seed=SEED),
    "generic_word_seed": GENERIC_WORD_SEED,
    "run": {"level": 1, "owners": len(loads)},
    "chart": {"enrolled_seams": len(chart.edges), "faces": len(chart.faces),
              "faces_by_length": {str(n): sum(len(f) == n for f in chart.faces) for n in (5, 6)},
              "face_free_seams": len(L1["face_free_seams"])},
    "smallest_closed_route": {"owners": list(route), "seams": [list(e) for e in route_seams],
                              "registered_strict_seam_on_route": [25, 66], "its_service_rank": 8,
                              "home_loads": {str(o): loads[o] for o in route}},
    "incident_fields": {"names": list(fields), "route_face_value_thirds_after_one_step": face_values},
    "a_route_census": {"sharp_stock_words": 7 ** 5, "oriented_route_seams": len(oriented),
                       "operations": ["repair", "exchange"], "registered_term_calls": term_calls,
                       "result": "identical stocks, collars, amplitudes and written shifts under all four fields"},
    "b_primary_settlement": {
        "services": len(services), "strict": len(strict), "ranks": len(ranks),
        "terms_per_replay": replays,
        "result": "identical matter records, coincidence pattern and added seam and face readings under all four fields",
    },
    "c_archived_flux_changes": {"services_matched": matched,
                                "result": "the archived sharp shot is one of the replayed terms at every enrolled seam"},
}
print(write("level1-census.json", result), end="")

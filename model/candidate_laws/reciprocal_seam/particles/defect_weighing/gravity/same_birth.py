"""Measure electric dressing and a free two-face signal on the same native charged birth."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
RER = next(p for p in HERE.parents if (p / "model/executable_model").is_dir())
sys.path.insert(0, str(RER))
from model.candidate_laws.reciprocal_seam.electric import (
    ElectricField,
    CHARGE_THIRDS,
    swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange import (
    staged_echo as stage,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.route_field_clocks import (
    STEP,
)

HISTORY = 9
RIM = stage.RIM
SENDER = RIM[0]
SECOND_FACE = [1597150009, 1597150011, 1597150010, 1597150013, 1597150015, 1597150014]
FACES = [RIM, SECOND_FACE]
# Oriented containing-face seams, private to their corresponding face.
TAPS = [(SENDER, RIM[1]), (SECOND_FACE[3], SECOND_FACE[4])]


def field_on(edges, initial):
    return ElectricField(edges, initial, faces=FACES)


def hop(field, stocks, a, b):
    term = swap_term(stocks[a], stocks[b], field.read(a, b))
    field.apply_term(a, b, term)
    stocks[a], stocks[b] = term.left, term.right
    assert term.amplitude == 1 and field.enclosed([a]) == CHARGE_THIRDS[stocks[a]]
    assert field.enclosed([b]) == CHARGE_THIRDS[stocks[b]]


def prepare(schedule):
    forming, initial, stocks = stage.form(0)
    seams = sorted(
        {
            tuple(sorted((a, b)))
            for a, b in [
                *forming,
                *(edge for f in FACES for edge in stage.closed_loop(f)),
            ]
        }
    )
    field = field_on(seams, initial)
    stocks = dict.fromkeys({i for edge in seams for i in edge}, stage.VACANT) | stocks
    hop(field, stocks, stage.SOURCE, SENDER)
    assert (
        CHARGE_THIRDS[stocks[SENDER]] == -3
        and CHARGE_THIRDS[stocks[stage.PARTNER]] == 0
    )
    pointer = 0
    for delta in schedule:
        target = (pointer + delta) % 6
        assert CHARGE_THIRDS[stocks[RIM[target]]] == 0
        hop(field, stocks, RIM[pointer], RIM[target])
        pointer = target
    assert pointer == 0 and stocks[SENDER] == stage.WEAK_DOWN
    records = {edge: field.read(*edge) for edge in seams}
    return seams, records, stocks


def clock_receipts(edges):
    # Each clock uses its own non-shared seam on a matched calibration preparation of
    # the same two-face circuit. Seed one circulation per face before opening any arm.
    initial = {e: Q(0) for e in edges}
    for f in FACES:
        for a, b in stage.closed_loop(f):
            initial[tuple(sorted((a, b)))] += 1 if a < b else -1
    clock = field_on(edges, initial)
    marks = [[field_word, Q(0)] for field_word in (clock.read(*edge) for edge in TAPS)]
    histories = [[tuple(mark)] for mark in marks]
    for _ in range(HISTORY):
        old = [clock.read(*e) for e in TAPS]
        clock.step(STEP)
        for s, head in enumerate(TAPS):
            value = clock.read(*head)
            histories[s].append((value, (value - old[s]) / STEP))
    assert histories[0] == histories[1] and all(
        len(set(h)) == HISTORY + 1 for h in histories
    )
    return histories


def signal(edges, records, stocks, sign, delay):
    field = field_on(edges, records)
    stocks = stocks.copy()
    histories = [[field.read(*head)] for head in TAPS]
    for t in range(HISTORY):
        if t == delay and sign:
            hop(field, stocks, RIM[0], RIM[sign])
        field.step(STEP)
        for history, head in zip(histories, TAPS, strict=True):
            history.append(field.read(*head))
    return histories


def sharp_budget(edges, stocks):
    load = Q(0)
    odd = Q(0)
    for a, b in edges:
        x, y = stocks.get(a, 0), stocks.get(b, 0)
        # All occupied stocks on this preparation are singles.
        assert 0 <= x < 6 and 0 <= y < 6
        load += 8 * int(bool(x) != bool(y))
        odd += Q(int(x != y), 2)
    return load, odd


def neutral_partner_controls(graph):
    seams, records, stocks = prepare([1, -1] * 3)
    targets = sorted(graph[stage.PARTNER])
    assert len(targets) == 3 and stage.SOURCE in targets
    sites = set(targets) | {owner for owner, stock in stocks.items() if stock}
    bonds = {tuple(sorted((a, b))) for a in sites for b in graph[a]}
    extended = sorted(set(seams) | bonds)
    records = {e: records.get(e, Q(0)) for e in extended}
    stocks = {
        owner: stocks.get(owner, stage.VACANT) for edge in extended for owner in edge
    }
    outputs = {}
    before_complete = sharp_budget(bonds, stocks)
    pulse_panels = [(0, 0), (1, 0), (-1, 0), (1, 2)]
    baseline = [
        signal(extended, records, stocks, sign, delay) for sign, delay in pulse_panels
    ]
    for other in targets:
        field = field_on(extended, records)
        changed = stocks.copy()
        assert (
            changed[other] == stage.VACANT and changed[stage.PARTNER] == stage.WEAK_UP
        )
        assert (
            CHARGE_THIRDS[changed[other]] == CHARGE_THIRDS[changed[stage.PARTNER]] == 0
        )
        hop(field, changed, stage.PARTNER, other)
        moved = {e: field.read(*e) for e in extended}
        assert records == moved and changed[SENDER] == stocks[SENDER] == stage.WEAK_DOWN
        incident = sorted(
            {tuple(sorted((a, b))) for a in (stage.PARTNER, other) for b in graph[a]}
        )
        before = sharp_budget(incident, stocks)
        after = sharp_budget(incident, changed)
        diff = tuple(b - a for a, b in zip(before, after, strict=True))
        after_complete = sharp_budget(bonds, changed)
        assert (
            tuple(b - a for a, b in zip(before_complete, after_complete, strict=True))
            == diff
        )
        assert sum(diff) == (-33 if other == stage.SOURCE else 0)
        trials = [
            signal(extended, moved, changed, sign, delay)
            for sign, delay in pulse_panels
        ]
        assert trials == baseline
        hop(field, changed, other, stage.PARTNER)
        assert stocks == changed and all(records[e] == field.read(*e) for e in extended)
        outputs[str(other)] = {
            "changed_bonds": incident,
            "local_material_before": str(sum(before)),
            "local_material_after": str(sum(after)),
            "load_change": str(diff[0]),
            "exchange_mean_change": str(diff[1]),
            "total_material_change": str(sum(diff)),
            "all_raw_source_and_receiver_traces_identical": True,
        }
    return {
        "fixed_lower_owner": SENDER,
        "neutral_partner_origin": stage.PARTNER,
        "complete_initial_contact_budget": str(sum(before_complete)),
        "completed_incident_service_bonds": len(bonds),
        "comparisons": outputs,
        "raw_receiver_no_pulse_positive_opposite_delayed": [
            list(map(str, trial[1])) for trial in baseline
        ],
    }


def run():
    old = json.loads(
        (Path(stage.__file__).parent / "observer-route-clocks.json").read_bytes()
    )
    mounted = (
        Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
        / old["release"]
        / "observations"
        / old["run"]
        / "manifest.json"
    )
    assert sha256(mounted.read_bytes()).hexdigest() == old["manifest_sha256"]
    rows, graph = stage.graph_for(stage.CAMERAS, "face")
    assert (
        sha256((stage.CAMERAS / "face.json").read_bytes()).hexdigest()
        == old["camera_sha256"]
    )
    assert old["source"] == stage.SOURCE and old["rim"] == RIM
    assert (
        rows[stage.SOURCE][6][rows[stage.SOURCE][4].index(stage.PARTNER)],
        rows[stage.SOURCE][7][rows[stage.SOURCE][4].index(stage.PARTNER)],
    ) == (18, 1)
    assert all(
        b in graph[a] and a in graph[b] for f in FACES for a, b in stage.closed_loop(f)
    )
    # Check the physical cyclic ordering at each vertex in addition to reciprocal custody.
    for f in FACES:
        for i, b in enumerate(f):
            peers = rows[b][4]
            assert peers[(peers.index(f[i - 1]) + 1) % 3] == f[(i + 1) % len(f)]
    variants = {
        "out_and_back": [1, -1] * 3,
        "positive_tour": [1] * 6,
        "negative_tour": [-1] * 6,
    }
    metrics = {}
    response = {}
    raw = {}
    stocks_before = None
    for name, moves in variants.items():
        seams, records, stocks = prepare(moves)
        if stocks_before is None:
            stocks_before = stocks
        assert stocks == stocks_before
        circumference = [
            records[tuple(sorted((a, b)))] * (1 if a < b else -1)
            for a, b in stage.closed_loop(RIM)
        ]
        metrics[name] = {
            "total_electric_units": str(sum(v * v for v in records.values()) / 18),
            "rim_oriented_flux": list(map(str, circumference)),
        }
        base = signal(seams, records, stocks, 0, 0)
        raw[name] = base[1]
        response[name] = {}
        for label, sign, delay in [
            ("positive", 1, 0),
            ("opposite", -1, 0),
            ("delayed", 1, 2),
        ]:
            sent, received = signal(seams, records, stocks, sign, delay)
            residuals = [a - b for a, b in zip(received, base[1], strict=True)]
            response[name][label] = residuals
    for n in ("positive_tour", "negative_tour"):
        assert (
            Q(metrics[n]["total_electric_units"])
            - Q(metrics["out_and_back"]["total_electric_units"])
            == 3
        )
        assert response[n] == response["out_and_back"]
        assert raw[n] != raw["out_and_back"]
    words = clock_receipts(seams)
    delta = response["out_and_back"]
    onset = {k: next(i for i, v in enumerate(row) if v) for k, row in delta.items()}
    assert onset["delayed"] == onset["positive"] + 2
    assert delta["positive"][:-2] == delta["delayed"][2:]
    assert all(
        a == -b for a, b in zip(delta["positive"], delta["opposite"], strict=True)
    )
    return dict(
        release=old["release"],
        run=old["run"],
        run_manifest_sha256=old["manifest_sha256"],
        camera_sha256=old["camera_sha256"],
        archived_birth=[stage.SOURCE, stage.PARTNER],
        staged_charge_owner=SENDER,
        faces=FACES,
        sender_receiver_local_taps=TAPS,
        equal_sharp_final_stocks=True,
        source_preparations=metrics,
        source_budget_contrast="3",
        freely_evolved_sham_receiver_raw={k: list(map(str, v)) for k, v in raw.items()},
        local_clock_words=[list(map(str, p)) for p in words[1]],
        all_source_preparations_same_differential_receiver_records={
            k: list(map(str, v)) for k, v in delta.items()
        },
        first_mark_on_receiver_clock=onset,
        same_charge_neutral_partner_material_budget=neutral_partner_controls(graph),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    out = HERE / "same-birth.json"
    if args.verify:
        assert data == out.read_text()
    else:
        out.write_text(data)
    print(
        "Verified the same charged birth, energy contrast, calibrated local clocks and free signal controls."
    )

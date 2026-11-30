"""Compare the scalar step on direct and detour routes with a joined loop-field read."""

import argparse
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..charged_address_doublet.__main__ import clean, close
from ..collective_scalar_clock.__main__ import ensemble
from ..posted_charge_memory.__main__ import PORTS, booked_words
from ..vertex_or_transient.__main__ import verify
from ..weak_scalar_record.__main__ import X, Y, probe_frame
from ...lepton_search.direct_x_arrival import booking, work
from ...lepton_search.electron_spin_charge import charge_readout
from ...lepton_search.shared_gauge_link.__main__ import tag


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "receipt.json"
TRIANGLE = (PORTS[0], 1, PORTS[1])
EDGES = (PORTS, TRIANGLE[:2], TRIANGLE[1:])
BOOKED_EDGES = {tuple(sorted(edge)) for edge in EDGES}
BOUNDARY = np.array([[-1, -1, 0], [0, 1, -1], [1, 0, 1]])
DIRECT = np.array([1, 0, 0])
DETOUR = np.array([0, 1, 1])
CIRCULATION = DIRECT - DETOUR
LOADS = np.eye(3, dtype=int)
ARMS = ("distinct_field", "aligned_field", "copied_then_aligned", "bare_exchange", "posted_word")
SHOTS = 2**20
SEEDS = (278117, 278129)
RADIUS = sqrt(log(2 * len(SEEDS) * 3 * 2 * 2 * len(ARMS) * 6 / .01) / (2 * SHOTS))


def three_port_words(sweep, raw):
    order = range(30) if sweep % 2 else reversed(range(30))
    schedule = [(tuple(map(int, work.lab.law.LABELLING[i])), raw[i]) for i in order]
    schedule.append(((work.lab.PORTS[0],), raw[31]))
    return [(edge, sample) for edge, sample in schedule if set(edge).intersection(TRIANGLE)]


def local_factors(word):
    factors = [np.eye(6, dtype=complex) for _ in TRIANGLE]
    for edge, byte in word:
        geometry = work.lab.PORTS if len(edge) == 1 else edge
        turn = work.lab.sim.rotation(*geometry, byte.bit_count())
        close(turn[:3, 3:], 0)
        close(turn[3:, :3], 0)
        factors = [turn @ prior if port in edge else prior
                   for port, prior in zip(TRIANGLE, factors, strict=True)]
    return factors


def material_chart(factors, frame, clear):
    chart = []
    for marker in range(3):
        components = []
        for axis in frame.T:
            eligible = [turn @ tag(axis if index == marker else blank, index == marker)
                        for index, (turn, blank) in enumerate(zip(factors, clear, strict=True))]
            components.append(np.kron(np.kron(*eligible[:2]), eligible[2]))
        chart.append(components)
    code = np.array(chart).reshape(9, 216)
    close(code @ code.conj().T, np.eye(9))
    charge_readers = np.array(np.indices((6, 6, 6)).reshape(3, 216) >= 3, dtype=int)
    close(charge_readers @ abs(code.T)**2, np.repeat(LOADS, 3, axis=1))
    return code.reshape(3, 3, 216)


def scalar_records(trace, shifted, spectator):
    offered = np.outer(X, spectator).reshape(-1)
    outputs = []
    for projector in (trace, shifted):
        flag = projector @ offered
        output = np.stack((offered - flag, flag), axis=-1).reshape(3, 3, 2)
        close(np.vdot(flag, flag).real, 1/6)
        close(np.vdot(output, output).real, 1)
        outputs.append(output)
    return outputs


def terminal_law(records, chart, address, arm):
    sign = 1-2*address
    source, dest = 2*address, 2*(1-address)
    initial_field = address*DIRECT
    assert np.array_equal(LOADS[0]+BOUNDARY @ initial_field, LOADS[source])
    if arm == "posted_word":
        dest = source
    direct_field = initial_field.copy()
    detour_field = initial_field.copy()
    if arm not in ("bare_exchange", "posted_word"):
        direct_field += sign*DIRECT
        first, second = (1, 2) if sign == 1 else (2, 1)
        detour_field[first] += sign
        close(LOADS[0]+BOUNDARY @ detour_field, LOADS[1])
        detour_field[second] += sign
        close(direct_field-detour_field, sign*CIRCULATION)
        close(BOUNDARY @ direct_field, BOUNDARY @ detour_field)
    retained = [None, None]
    if arm == "copied_then_aligned":
        retained = [direct_field.tolist(), detour_field.tolist()]
    if arm in ("aligned_field", "copied_then_aligned"):
        detour_field = detour_field + sign*CIRCULATION
        close(direct_field, detour_field)
    paths = [records[address], records[1-address] if dest != source else records[address]]
    fields = [direct_field, detour_field]
    keys = [tuple(f) + tuple(copy or []) for f, copy in zip(fields, retained, strict=True)]
    keys = list(dict.fromkeys(keys))
    laws = np.zeros((2, len(keys), 2, 2))
    for bin_index, herald in enumerate((1, -1)):
        for key_index, key in enumerate(keys):
            out = sum((coefficient*record for coefficient, record, field, copy in
                       zip((1, herald*(dest-1)), paths, fields, retained, strict=True)
                       if tuple(field) + tuple(copy or []) == key), start=np.zeros_like(paths[0]))/2
            physical = chart[dest].T @ out.reshape(3, -1)
            compare = (chart[dest].conj() @ physical).reshape(out.shape)
            close(compare, out)
            sampled = abs(compare)**2
            laws[bin_index, key_index] = np.stack((sampled[0].sum(axis=0),
                                                   sampled[1:].sum(axis=(0, 1))), axis=-1)
    close(laws.sum(), 1)
    gauss = [bool(np.array_equal(LOADS[0]+BOUNDARY @ np.array(key[:3]), LOADS[dest])) for key in keys]
    return laws, [{"field_word": list(map(int, key[:3])),
                   "circulation_read": float(CIRCULATION @ np.array(key[:3]))/3,
                   "retained_copy": list(map(int, key[3:])), "Gauss": good}
                  for key, good in zip(keys, gauss, strict=True)], dest


def draw(rng, laws, address, meters):
    p = np.clip(laws.ravel(), 0, 1)
    counts = rng.multinomial(SHOTS, p/p.sum()).reshape(laws.shape)
    accepted_fields = [meter["Gauss"] for meter in meters]
    law = laws[1-address, accepted_fields]
    measured = counts[1-address, accepted_fields]/SHOTS
    assert abs(measured.sum()-law.sum()) < RADIUS
    assert abs(measured[:, 1, 0].sum()-law[:, 1, 0].sum()) < RADIUS
    assert abs(counts[:, accepted_fields].sum()/SHOTS-laws[:, accepted_fields].sum()) < RADIUS
    return counts.tolist()


def panel(word, frame, clear, references, rngs):
    chart = material_chart(local_factors(word), frame, clear)
    triangle_words = [{"ports": edge, "word": f"{byte:02x}"}
                      for edge, byte in word if edge in BOOKED_EDGES]
    assert len(triangle_words) == 3
    event_ports = [entry["ports"] for entry in triangle_words]
    forward_in_word = event_ports.index((1, 8)) < event_ports.index((1, 9))
    controls = []
    for label, records in references.items():
        for address in (0, 1):
            for arm in ARMS:
                laws, meters, final = terminal_law(records, chart, address, arm)
                claimed = 2*(1-address)
                accepted = laws[1-address, [meter["Gauss"] for meter in meters]]
                compensated_move = float(sum(laws[:, j].sum() for j, meter in enumerate(meters)
                                             if final == claimed and meter["Gauss"]))
                if arm in ("distinct_field", "copied_then_aligned"):
                    close(accepted.sum(), .5)
                    close(accepted[:, 1, 0].sum(), 1/36)
                if arm == "aligned_field":
                    close(accepted.sum(), 0 if label == "matched" else 1/9)
                close(compensated_move, 0 if arm in ("bare_exchange", "posted_word") else 1)
                if arm == "bare_exchange":
                    assert not any(meter["Gauss"] for meter in meters)
                controls.append({"scalar": label, "right_launch": address, "control": arm,
                                 "final_port": TRIANGLE[final], "same_event_field_meters": meters,
                                 "compensated_step_probability": compensated_move,
                                 "probabilities_by_herald_field_flag_tag": laws,
                                 "simulated_counts_by_herald_field_flag_tag":
                                     [draw(rng, laws, address, meters) for rng in rngs]})
    return {"triangle_archive_words": triangle_words, "detour_forward_order_in_posted_word": forward_in_word,
            "comparisons": controls}


def run():
    words, archive = booked_words()
    frame, host, _, record = booking()
    owners, _, stocks, _ = work.enrolled()
    assert len(owners) == 2 and (record["source"], record["clear_receiver"]) == PORTS
    charge = charge_readout(frame[:, 0])
    assert charge["source_minus_clear_reference_coulomb_units"] == 1
    clear = (stocks[0, PORTS[0]], stocks[0, TRIANGLE[1]], host)
    captured = json.loads(work.lab.RECEIPT.read_bytes())["capture"]
    design = json.loads((HERE.parent / "collective_scalar_clock" / "design.json").read_bytes())
    trace, _, _, _, _, mismatch = ensemble(design)
    specimen = (X + Y)/sqrt(2)
    turn = np.kron(np.eye(3), probe_frame(specimen))
    references = {"matched": scalar_records(trace, trace, specimen),
                  "rotated": scalar_records(trace, turn@trace@turn.T, specimen)}
    close([np.vdot(*pair) for pair in references.values()], [1, 7/9])
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    panels = []
    for date, ordinary in words:
        word = three_port_words(date, bytes.fromhex(captured[f"sign{date}"])[:33])
        assert [(edge, b) for edge, b in word if set(edge).intersection(PORTS)] == ordinary
        panels.append({"sweep": date, **panel(word, frame, clear, references, rngs)})
    return clean({"archive": archive, "booking": record, "charge_reference": charge,
                  "field_edges_in_record_order": EDGES, "ordered_vertices": TRIANGLE,
                  "route_difference_field": CIRCULATION.tolist(), "trace_residual": mismatch,
                  "shots_per_setting": SHOTS, "bank_seeds": SEEDS,
                  "simultaneous_99_probability_radius": RADIUS, "panels": panels})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print("Verified compensated scalar returns with the same or distinguishable cycle records.")

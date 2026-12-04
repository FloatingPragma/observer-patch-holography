"""Time and resolve a two-mark flight on the charged routes lifted to physical ports."""

from collections import Counter
from copy import deepcopy
from fractions import Fraction as Q
from functools import cache
from itertools import pairwise
from math import ceil, floor, tau

import networkx as nx

from .....electric import CHARGE_THIRDS, ElectricField, swap_term
from ....row_29.finite_pulse import STEP
from . import compatibility, line, timing


@cache
def bench():
    chart, keys, _, taps, _, (_, owner_stocks, _, _) = line.layout()
    reserved = {a: timing.chip(a)[0] for a in line.TIMING_ROWS}
    frame = compatibility.physical_layout(reserved)
    mouths, trees, anchors, edges = frame
    faces = [compatibility.primitive_loop(chart.faces[k], mouths, trees) for k in keys]
    taps = [((a, mouths[a,b]), (b, mouths[b,a])) for a, b in taps]
    programs = {w: [pair for _, _, word in compatibility.plan_swaps(0, w, frame) for pair in word]
                for w in (-1, 1)}
    graph = nx.from_edgelist(edges)
    labels = dict.fromkeys(graph, 0)
    for owner, anchor in anchors.items():
        labels[anchor] = owner_stocks[owner]
    charged, = [v for v, label in labels.items() if CHARGE_THIRDS[label]]
    forbidden = {(a, p) for a, ports in reserved.items() for p in ports}
    if CHARGE_THIRDS[labels[charged]] != -3:
        raise ValueError("Primitive charge reference requires one negative weak stock")
    graph.remove_nodes_from(forbidden)
    paths = nx.single_source_shortest_path(graph, charged)
    # The compact aperture ends before the full camera's external colour
    # references. Balance this separate lift on three untouched ports.
    touched = {v for word in programs.values() for pair in word for v in pair}
    if forbidden & touched:
        raise ValueError("Primitive flight crosses a material clock")
    candidates = sorted((v for v in paths if labels[v] == 0 and v not in touched),
                        key=lambda v: (len(paths[v]), v))
    references = candidates[:3]
    if len(references) != 3:
        raise ValueError("Primitive aperture lacks three stationary charge references")
    initial = Counter()
    for v in references:
        labels[v] = 1
        for a,b in pairwise(paths[v]):
            initial[tuple(sorted((a,b)))] += -1 if a < b else 1
    field = ElectricField(edges, initial, faces=faces)
    if field.divergence() != {v: CHARGE_THIRDS[s] for v,s in labels.items()}:
        raise ValueError("Unbalanced primitive preparation")
    return field, labels, programs, taps, references, compatibility.gram(faces)


def acquire(plan, last):
    parked, initial, programs, taps, _, _ = bench()
    field, blank = deepcopy(parked), deepcopy(parked)
    labels = initial.copy()
    writes, near, far, exact = [], [], [], []
    for t in range(1, last+1):
        weight = plan.get(t, 0)
        old = field.read(*taps[0])
        for p,q in programs.get(weight, ()):
            term = swap_term(labels[p], labels[q], field.read(p,q))
            field.apply_term(p, q, term)
            labels[p], labels[q] = term.left, term.right
        mark = (field.read(*taps[0])-old)/Q(3)
        if mark != weight or labels != initial:
            raise ValueError("Booked write failed at the primitive launching mouth")
        if mark:
            writes.append((t, int(mark)))
        before = [(field.read(*tap), blank.read(*tap)) for tap in taps]
        field.step(STEP)
        blank.step(STEP)
        for tap, (start, parked_start), bank in zip(taps, before, (near, far), strict=True):
            end, parked_end = field.read(*tap), blank.read(*tap)
            bank.append(round(end*line.GRID)-round(start*line.GRID)
                        -round(parked_end*line.GRID)+round(parked_start*line.GRID))
            if bank is far:
                exact.append(end-start-parked_end+parked_start)
    if field.divergence() != blank.divergence() or blank.divergence() != parked.divergence():
        raise ValueError("The primitive steps lost charge on the matched preparations")
    return writes, near, far, exact


def unwrap_even(dense, even):
    """Use a local dense copy to choose the branch of each independently sampled cosine."""
    whole_turn = floor(tau*1e9), ceil(tau*1e9)
    used = set()
    rows = []
    for lo, hi in dense:
        choices = []
        for k, (a,b) in enumerate(even):
            for fold, (x,y) in enumerate(((a,b), (whole_turn[0]-b, whole_turn[1]-a))):
                if max(2*lo, x) <= min(2*hi, y):
                    choices.append((k, fold, [x,y]))
        if len(choices) != 1 or choices[0][0] in used:
            raise ValueError("Dense read fails to choose a unique retained line and winding")
        k, fold, angular_span = choices[0]
        used.add(k)
        rows.append({"retained_line_index": k, "beyond_half_turn": bool(fold),
                     "unwrapped_nanoradians_per_two_kicks": angular_span})
    return rows


def result():
    _, _, _, taps, references, gram = bench()
    writes, near, far, exact = acquire(line.MARKS, line.TICKS)
    _, _, training, impulse = acquire({1: 1}, timing.STOP)
    events = timing.decode_counts(far[:timing.STOP], training)
    if events != timing.decode_arrivals(exact[:timing.STOP], impulse):
        raise ValueError("Primitive digitization changes the recovered marker events")
    if writes != [(5, 1), (29, -1)] or events != [(6, 1), (30, -1)]:
        raise ValueError("The primitive source and receiver lost the registered marker events")
    word = "phase_nanoradians_per_retained_interval"
    fits = [line.spectrum(bank, stride) for bank, stride in ((near,1), (far,1), (far,2))]
    source, receiver, skipped = (fit[word] for fit in fits)
    assignment = unwrap_even(receiver, skipped)
    return {"field_step": str(STEP), "primitive_gram": gram,
            "source_and_receiver_rims": taps, "stationary_primitive_reference_ports": references,
            "marks": {"source": writes, "receiver": events},
            "receiver_training_meter": training, "receiver_mark_meter": far[:timing.STOP],
            "source_phase_nanoradians": source, "receiver_phase_nanoradians": receiver,
            "receiver_even_principal_nanoradians": skipped, "dense_matched_even_lines": assignment,
            "receiver_even_unwrapped_nanoradians": [r["unwrapped_nanoradians_per_two_kicks"] for r in assignment],
            "fit_counts_and_disjoint_held_window_counts": [[r["fit_readings"],r["held_windows"]] for r in fits],
            "root_bounds_in_trillionths": [r["twice_cosine_in_trillionths"] for r in fits]}

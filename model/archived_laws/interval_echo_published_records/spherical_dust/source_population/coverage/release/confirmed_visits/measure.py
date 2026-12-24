"""Generate confirmed ordinary visits, native return records and two independent work readouts."""

import argparse
from fractions import Fraction
import json
from math import pi
from pathlib import Path
import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.experiments.interval_echo_shell_flux.product_address.green_response.material_recoil.overlap_source.native_boundary.stock.aperture import (
    fluctuation_return as clock,
)
from .. import transport
from ..ordinary_probes import measure as instruments
from ..regional_reference import flight
from . import spatial

HERE = Path(__file__).resolve().parent
SHOTS = 2**36


def transit(p, m, visits, L, gain=0.25):
    single = gain * p**visits
    h = -np.expm1(m * np.log1p(-single))
    root = np.sqrt(h)
    return float(root * np.tanh(L * np.arctanh(root))) if root < 1 else 1.0


def actual_return(p, m, visits, L, n, rng, raw=None, frozen=False, gain=0.25):
    """Every pair of clock hops is sampled. The joined mode also walks every survey path."""
    alive = np.arange(n)
    at = np.zeros(n, dtype=int)
    successes = np.zeros(n, bool)
    total = 0
    frozen_value = rng.random(n) < p**visits if frozen else None
    assert not frozen or m == 1
    for _ in range(30000):
        if not len(alive):
            break
        total += len(alive)
        shift = rng.integers(4, size=len(alive))
        at[alive] = (at[alive] + (shift == 0) - (shift == 3).astype(int)) % L
        if raw is not None:
            # A failed read already disqualifies this labelled emitter at this opportunity.
            # Other trials and all source-off and quiet opportunities stay enrolled.
            car, start, deadline, tickets, write, head_source = raw
            passage = np.zeros(len(alive), bool)
            for _ in range(m):
                ids = np.flatnonzero(~passage)
                for _ in range(visits):
                    if not len(ids):
                        break
                    ids = ids[spatial.native_walk(car, start, deadline, len(ids), rng)]
                if len(ids):
                    word = rng.choice([1, 3], size=len(ids))
                    head = write[word, rng.integers(write.shape[1], size=len(ids))] // 9
                    assert np.all(np.abs(head_source[head]) == 1)
                    old = rng.choice([1, 3], size=len(ids))
                    dest = tickets[
                        9 * head + old, rng.integers(tickets.shape[1], size=len(ids))
                    ]
                    passage[ids] = dest % 9 != old
        elif frozen:
            passage = frozen_value[alive] & (rng.random(len(alive)) < gain)
        else:
            # Independent fresh ordinary paths are compressed to their exact single-path law.
            ids = rng.binomial(m, p**visits, size=len(alive))
            passage = rng.binomial(ids, gain) > 0
        successes[alive[passage]] = True
        alive = alive[~passage & (at[alive] != 0)]
    assert len(alive) == 0
    return successes, total


def material_readout():
    h0, h1 = law.local_term_parts()
    h = h0 + 8 * h1
    echo = law.echo()
    energies = []
    delays = (pi / 8, pi)
    gates = [expm(-1j * t * h) for t in delays]
    dots = []
    for load in (law.SRC.index((1, 0)), law.SRC.index((0, 1))):
        out = np.flatnonzero(abs(echo[:, load]) > 1e-10)
        assert len(out) == 2 and all(
            abs(abs(echo[o, load]) ** 2 - 0.5) < 1e-12 for o in out
        )
        for o in out:
            # A full ordinary blank swap transfers the load to a detector rail.
            # The parked written head now sits between two vacant endpoints.
            assert sum(law.SRC[o % 9]) == 1
            v = 9 * (o // 9)
            energies.append(float(h[v, v]))
            dots.append(
                [
                    float(np.sum(abs(U[:, v] - np.eye(len(h))[:, v]) ** 2) / 4)
                    for U in gates
                ]
            )
    swap = expm(-1j * pi * h)
    assert abs(abs(swap[1, 3]) ** 2 - 1) < 1e-12
    np.testing.assert_allclose(energies, 8.5, atol=1e-12)
    blank = np.array(
        [np.sum(abs(U[:, 0] - np.eye(len(h))[:, 0]) ** 2) / 4 for U in gates]
    )
    np.testing.assert_allclose(blank, 0, atol=1e-12)
    return np.mean(dots, axis=0), blank


def rail_spectra():
    src, digest = instruments.source_process()
    car = transport.federation(1)
    sec = transport.PairSector(car)
    digits, starts, v = transport.launch(car, sec)
    mask = flight.cuts(car, digits)["seam"]
    region = flight.layout(car, sec, mask)
    pulses = flight.local_pulses(8)
    dark = []
    for wave in v.T:
        ptr = flight.native_pointers(car, sec, wave, 8, pulses)
        dark.append(flight.measure_cut(car, sec, region, ptr, 8, pulses)[3])
    menu = float(sum(region["wc"]) + sum(region["priv"]))
    return src["dense"], src["sparse"][[1, 0, 3, 2]], np.array(dark), menu, digest


def run():
    survey = spatial.survey()
    tickets, write, head, op = clock.native()
    alpha = float(next(v for i, v in enumerate(op[1]) if abs(head[i]) == 1))
    assert alpha == 0.25 and all(
        v == 0 for i, v in enumerate(op[2]) if abs(head[i]) == 1
    )
    clock_boards = {str(n): len(clock.ring(n)[0]) // 2 for n in (0, 1)}
    L = 23
    assert L in clock_boards.values()
    # The short return counter uses a 6-site internal circuit with the same fair direction service.
    from model.executable_model import cell
    import networkx as nx

    graph = nx.Graph(cell().seams)
    six = next(
        path + [path[0]]
        for path in nx.all_simple_paths(graph, 0, 1, cutoff=5)
        if len(path) == 6 and graph.has_edge(path[-1], 0)
    )
    assert len(set(six[:-1])) == 6
    line, blank = material_readout()
    dense, sparse, rail, menu, digest = rail_spectra()
    rng = np.random.default_rng(19134305)
    cases = {}
    selected = [
        "20/" + str(spatial.adjacent_start(transport.federation(0))) + "/32",
        "80/" + str(spatial.adjacent_start(transport.federation(1))) + "/128",
        "8/2",
        "24/3",
        "24/6",
    ]
    for key in selected:
        native = key in survey["native"]
        item = survey["native"][key] if native else survey["coordinate_chart"][key]
        p = item["predicted"] if native else item["p"]
        for m, v, length, control in (
            (1, 4, L, "fresh"),
            (4, 4, L, "fresh"),
            (16, 4, L, "fresh"),
            (4, 4, 3, "short_clock"),
            (4, 2, L, "single_pair"),
            (4, 1, L, "single_visit"),
            (1, 4, L, "frozen"),
            (4, 4, L, "double_probe"),
        ):
            a = 0.0 if control == "double_probe" else alpha
            frozen = control == "frozen"
            prediction = (
                p**v * transit(1, 1, 1, length, a)
                if frozen
                else transit(p, m, v, length, a)
            )
            n = 2**15
            hits, appointments = actual_return(
                p, m, v, length, n, rng, frozen=frozen, gain=a
            )
            law_word = (1 - prediction) * dense + prediction * sparse
            counts = rng.multinomial(SHOTS, law_word / law_word.sum())
            occupied = rng.binomial(
                SHOTS, np.clip(prediction * line + (1 - prediction) * blank, 0, 1)
            )
            phases = rng.binomial(SHOTS, np.clip(law_word @ rail, 0, 1))
            cases[f"{key}:{m}/{v}/{length}/{control}"] = dict(
                location=key,
                emitters=m,
                visits=v,
                L=length,
                control=control,
                return_counts=[int(hits.sum()), n - int(hits.sum())],
                appointments=appointments,
                words=counts.tolist(),
                head_dark=occupied.tolist(),
                rail_dark=phases.tolist(),
                predicted=prediction,
            )
    # An uncompressed test follows each ordinary path and the 99-dimensional
    # write/probe transition tickets all the way to a terminal return or receipt.
    car = transport.federation(0)
    start = spatial.adjacent_start(car)
    n = 2**14
    p = spatial.native_probability(car, start, 32)
    raw = (car, start, 32, tickets, write, head)
    hits, total = actual_return(p, 1, 4, L, n, rng, raw=raw)
    # Emit the two original writer bits by the actual stopped half-exchange sequence.
    pulse, _ = transport.source.native_apparatus()

    def physical_words(triggers):
        first = rng.integers(2, size=len(triggers))
        state = 1 - first
        stop = rng.geometric(0.5, len(first)).clip(max=9)
        # At 9 the original capped stopping raffle has the remaining 1/256 mass.
        for i in range(1, 10):
            dense_read = (~triggers) & (stop >= i)
            if np.any(dense_read):
                current = state[dense_read]
                state[dense_read] = (
                    rng.random(len(current)) < pulse[1, 1, current]
                ).astype(int)
            sparse_read = triggers & (stop == i)
            if np.any(sparse_read):
                current = state[sparse_read]
                state[sparse_read] = (
                    rng.random(len(current)) < pulse[i, 1, current]
                ).astype(int)
        state[triggers] = 1 - state[triggers]
        return np.bincount(2 * first + state, minlength=4).tolist()

    joined = dict(
        location=selected[0],
        emitters=1,
        visits=4,
        L=L,
        enrolled=n,
        arrivals=int(hits.sum()),
        appointments=total,
        words=physical_words(hits),
        prediction=transit(p, 1, 4, L, alpha),
    )
    calibration = dict(
        dense=dense.tolist(),
        reversed=sparse.tolist(),
        source_hash=digest,
        head_conditional_dark=line.tolist(),
        blank_dark=blank.tolist(),
        rail_sharp_dark=rail.tolist(),
        rail_menu=menu,
        ordinary_single_gain=alpha,
        ordinary_double_gain=0,
        ordinary_gap=1,
        short_cycle=six,
        native_return_half_lengths=clock_boards,
    )
    for size in (3, 23):
        q = Fraction(1, 64)
        assert clock.response(size, q) == clock.exact_first_step(size, q)
    return dict(
        schema=1,
        terminal_shots=SHOTS,
        confidence=0.99,
        comparison_budget=4096,
        survey=survey,
        calibration=calibration,
        cases=cases,
        joined=joined,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    j = run()
    path = HERE / "records.json"
    raw = json.dumps(j, separators=(",", ":"), default=lambda v: v.item()) + "\n"
    if a.write:
        path.write_text(raw)
    else:
        transport.source.exterior_reader.check_archive(
            json.loads(raw), json.loads(path.read_bytes())
        )
    print(j["joined"], len(j["cases"]))

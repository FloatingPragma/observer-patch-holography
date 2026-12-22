"""An observer-only heavy-light double difference on trace-singlet production lines."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from model.experiments.mamenas_visser_family_measurements.quarks.mass import (
    __main__ as prior,
)

HERE = Path(__file__).resolve().parent
SHOTS = 2**17
SEEDS = (918301, 918319)
CELLS = ("CE", "CD", "FE", "FD")
STOPS = (1, 4, 16, 64, 79)
ERR = np.sqrt(2 * np.log(2 * 8192 / 0.005) / (4 * SHOTS))
# PDG 2026 charm splitting (explicit fit) and neutral B masses, MeV/c².
CHARM = (98.69, 0.05)
BS = (5366.93, 0.10)
BD = (5279.72, 0.08)
PHYSICAL = {
    "Dp": [1869.66, 0.05],
    "Dsp": [1968.35, 0.07],
    "Bs0": list(BS),
    "Bd0": list(BD),
    "Ds_minus_D": list(CHARM),
    "source": "https://pdg.lbl.gov/2026/tables/rpp2026-sum-mesons.pdf",
}
FRAMES = (np.eye(3), np.diag([1, 1j, -1]) @ prior.SHIFT)


def sub(a, b):
    return [a[0] - b[0], a[1] - b[2], a[2] - b[1]]


def div(a, b):
    if min(a[1], b[1]) <= 0:
        return None
    return [a[0] / b[0], a[1] / b[2], a[2] / b[1]]


def geometry(lines):
    charm = sub(lines["CE"], lines["CD"])
    bottom = sub(lines["FE"], lines["FD"])
    ratio = div(bottom, charm)
    return {
        "charm_difference": charm,
        "bottom_difference": bottom,
        "rectangle": sub(charm, bottom),
        "bottom_over_charm": ratio,
        "bottom_MeV_using_charm": None
        if ratio is None
        else [
            ratio[0] * CHARM[0],
            ratio[1] * (CHARM[0] - CHARM[1]),
            ratio[2] * (CHARM[0] + CHARM[1]),
        ],
    }


def coarse(raw):
    rec = prior.decode(raw)
    centre = rec["peak_tuning"]
    radius = rec["continuous_gap_radius"]
    return {
        "centre": centre,
        "identified_integer_lines": rec["joint_colour_lines"],
        "continuous": None
        if radius is None
        else [centre, centre - radius, centre + radius],
    }


def old_spectrum(lab):
    table = {key: coarse(pack["bins"]) for key, pack in lab["additive"].items()}
    if any(r["identified_integer_lines"] != [r["centre"]] for r in table.values()):
        raise ArithmeticError("The original singlet/energy reader refused a line")
    grid = []
    for i, j in combinations(prior.DIALS, 2):
        for a, b in combinations(prior.DIALS, 2):
            keys = (i + a, i + b, j + a, j + b)
            r = sub(
                sub(table[keys[0]]["continuous"], table[keys[1]]["continuous"]),
                sub(table[keys[2]]["continuous"], table[keys[3]]["continuous"]),
            )
            grid.append(r)
    native = {
        k: coarse(pack["bins"])
        for k, pack in lab["native_without_work_coupling"].items()
    }
    return table, {
        "all_rectangles": len(grid),
        "integer_zero": sum(r[0] == 0 for r in grid),
        "continuous_allows_zero": sum(r[1] <= 0 <= r[2] for r in grid),
        "named_old_continuous": geometry({k: table[k]["continuous"] for k in CELLS}),
        "native": native,
    }


def colour_effects(cell, tick, bookings, frame):
    i, j = map(prior.DIALS.index, cell)
    a, b = prior.local_frames((prior.tag(i), 1 - prior.tag(j)), bookings)
    a, b = np.linalg.matrix_power(a, tick), np.linalg.matrix_power(b, tick)
    u = np.kron(a, b)
    backgrounds, coupled = (
        u @ state @ u.conj().T for state in (prior.MATERIAL, prior.TRACE_DENSITY)
    )
    rows = []
    for base in prior.AXES:
        left, right = a @ frame @ base, b @ (frame @ base).conj()
        eq = sum(
            np.outer(v, v.conj())
            for v in (np.kron(left[:, i], right[:, i]) for i in range(3))
        )
        rows.append([np.trace(eq @ x).real for x in (backgrounds, coupled)])
    return np.clip(np.round(rows, 12), 0, 1)


def pulse(phi):
    return (
        np.eye(2) - 1j * np.array([[0, np.exp(-1j * phi)], [np.exp(1j * phi), 0]])
    ) / np.sqrt(2)


def acquisition(cell, gap, ref, lab, frame, rng, *, disabled=False):
    rows = {}
    for t in STOPS:
        free = np.diag(np.exp(-1j * t * np.array([ref, gap])))
        equal = colour_effects(cell, t, lab["bookings"], frame)
        settings = []
        for phi in (0.0, np.pi / 2):
            split = pulse(0.0)[:, 0] if not disabled else np.array([1, 0])
            terminal = (
                (pulse(phi).conj().T if not disabled else np.eye(2)) @ free @ split
            )
            spent = abs(terminal[1]) ** 2
            counts = []
            for bg, sg in equal:
                bins = np.array(
                    [
                        (1 - spent) * (1 - bg),
                        (1 - spent) * bg,
                        spent * (1 - sg),
                        spent * sg,
                    ]
                )
                bins = np.clip(bins.round(13), 0, 1)
                counts.append(rng.multinomial(SHOTS, bins / bins.sum()).tolist())
            settings.append(counts)
        rows[str(t)] = settings
    return rows


def intervals_for(row, t, allowed, reference):
    x = np.asarray(row)
    if x.shape != (2, 4, 4) or (x < 0).any() or not (x.sum(axis=2) == SHOTS).all():
        raise ValueError("Missing a joint meter and colour result")
    spent = x[:, :, 2:].sum(axis=(1, 2)) / (4 * SHOTS)
    witness = (x[:, :, 3].sum(axis=1) / SHOTS - spent) / 3
    cos, sin = 1 - 2 * spent[0], 2 * spent[1] - 1
    if abs(np.hypot(cos, sin) - 1) > np.sqrt(2) * ERR:
        return [], {"unresolved": "work pointer misses coherent unit circle"}
    angle = np.arctan2(sin, cos)
    radius = np.arcsin(np.sqrt(2) * ERR / np.hypot(cos, sin))
    lo, hi = allowed
    first = int(np.ceil((t * (lo - reference) - angle - radius) / (2 * np.pi)))
    last = int(np.floor((t * (hi - reference) - angle + radius) / (2 * np.pi)))
    intersections = []
    for turn in range(first, last + 1):
        centre = (angle + 2 * np.pi * turn) / t + reference
        intersections.append(
            [max(lo, centre - radius / t), min(hi, centre + radius / t)]
        )
    # Every basis has the same work success. The summed complete set of equal
    # effects gives the trace fidelity on that jointly converted subensemble.
    k = int(np.argmax(spent))
    fidelity = max(0.0, (witness[k] - 2 * ERR / 3) / (spent[k] + ERR / 2))
    if fidelity <= 0.5:
        return [], {"unresolved": "converted colour did not select a distinct singlet"}
    return intersections, {
        "positive_depleted": spent.tolist(),
        "converted_fidelity_lower": fidelity,
        "signed_phase": float(angle),
        "phase_radius": float(radius),
    }


def decode(rows, ref, coarse_interval):
    intervals = [coarse_interval[1:]]
    visits = {}
    train = None
    for t in STOPS:
        keep = []
        for allowed in intervals:
            feasible, info = intervals_for(rows[str(t)], t, allowed, ref)
            keep.extend(feasible)
        if not keep:
            return {"status": "incompatible return", "stopped_at": t}
        intervals = keep
        visits[str(t)] = {**info, "surviving_branches": len(keep)}
        if t == STOPS[-2] and len(keep) == 1:
            train = keep[0]
    if not train or len(intervals) != 1:
        return {"status": "ambiguous frequency", "visits": visits}
    return {
        "status": "resolved",
        "frequency": [sum(intervals[0]) / 2, *intervals[0]],
        "training_interval": train,
        "held_stop": STOPS[-1],
        "visits": visits,
    }


def run():
    raw = (prior.HERE / "results.json").read_bytes()
    source = json.loads(raw)
    construction = source["source_key_after_decoding"]
    labs = []
    for upstream, seed, frame in zip(source["labs"], SEEDS, FRAMES, strict=True):
        rng = np.random.default_rng(seed)
        table, old = old_spectrum(upstream)
        arms = {}
        held_half = None
        for label in ("additive", "CE contact", "half FE contact"):
            cells = {}
            for cell in CELLS:
                index = [prior.DIALS.index(k) for k in cell]
                gap = (
                    construction["dial_probe"][index[0]]
                    + construction["dial_conjugate"][index[1]]
                )
                ref = table[cell]["centre"]
                interval = table[cell]["continuous"]
                if label == "CE contact" and cell == "CE":
                    gap += construction["contact_shift"]
                    interval = coarse(upstream["contact_control"]["bins"])["continuous"]
                if label == "half FE contact" and cell == "FE":
                    gap -= 0.5
                    effects = colour_effects(
                        cell, prior.TICKS, upstream["bookings"], frame
                    )
                    # collect() also accepts the dephased column, unused here.
                    bins = prior.collect(
                        gap, np.column_stack([effects, effects[:, 1]]), rng
                    )
                    held_half = {"bins": bins, "decoded": coarse(bins)}
                    interval = held_half["decoded"]["continuous"]
                counts = acquisition(cell, gap, ref, upstream, frame, rng)
                result = decode(counts, ref, interval)
                cells[cell] = {
                    "reference": ref,
                    "coarse": interval,
                    "counts": counts,
                    "read": result,
                }
            if all(v["read"]["status"] == "resolved" for v in cells.values()):
                comparison = geometry(
                    {key: v["read"]["frequency"] for key, v in cells.items()}
                )
            else:
                comparison = None
            arms[label] = {"cells": cells, "comparison": comparison}
        off = acquisition(
            "CD", 0.0, table["CD"]["centre"], upstream, frame, rng, disabled=True
        )
        cut_spent = int(np.array(list(off.values()))[:, :, :, 2:].sum())
        labs.append(
            {
                "original_count_only": old,
                "clock_prefix": upstream["published_prefix"],
                "work_meter_reference": upstream["unit_meter_reference"],
                "new_half_contact_coarse": held_half,
                "arms": arms,
                "cut": {
                    "counts": off,
                    "spent": cut_spent,
                    "reader": decode(
                        off, table["CD"]["centre"], table["CD"]["continuous"]
                    ),
                },
            }
        )
    bdiff = BS[0] - BD[0]
    berr = BS[1] + BD[1]
    c = [CHARM[0], CHARM[0] - CHARM[1], CHARM[0] + CHARM[1]]
    b = [bdiff, bdiff - berr, bdiff + berr]
    physical_ratio = div(b, c)
    for lab in labs:
        splitting = lab["arms"]["additive"]["comparison"]["charm_difference"]
        lab["target_nonadditivity_in_meter_units_from_charm"] = [
            splitting[0] * (1 - physical_ratio[0]),
            splitting[1] * (1 - physical_ratio[2]),
            splitting[2] * (1 - physical_ratio[1]),
        ]
    return {
        "schema": "oph.mv.heavy_light_mesons.v1",
        "source_sha256": sha256(raw).hexdigest(),
        "source": "../../../../../experiments/mamenas_visser_family_measurements/quarks/mass/results.json",
        "seed": list(SEEDS),
        "outcomes": source["work_colour_outcomes"],
        "source_starts_per_basis_and_pointer": SHOTS,
        "signed_mean_bound": ERR,
        "all_stops": list(STOPS),
        "labs": labs,
        "target_map": {"D_s+": "CE", "D+": "CD", "anti-B_s0": "FE", "anti-B0": "FD"},
        "PDG": PHYSICAL,
        "physical_difference_and_conservative_one_sigma_boxes": {
            "charm": c,
            "bottom": b,
            "rectangle": sub(c, b),
            "bottom_over_charm": div(b, c),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = run()
    destination = HERE / "results.json"
    if args.check:
        if json.loads(destination.read_bytes()) != data:
            raise SystemExit("Heavy-light meson gap measurements differ.")
        print("Both stations reproduced every coarse and fine singlet gap comparison.")
    else:
        destination.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

"""Replay the source map of the common re-timing test on the registered Python law.

The replay shares no code with the Collider. It rebuilds the guarded source from
the archived enrollment with the registered electric law and the preparation of
the owning packages, computes every hand, the light echo and the tag again,
checks both exact statements, and compares each record with the acquired source map.
"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import cos, pi, sin
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.guard_reconstruction import reservoir as res
from model.candidate_laws.reciprocal_seam.openwave.row_26.paired_clock_chart import replay as pc
from model.candidate_laws.reciprocal_seam.openwave.row_27.localized_paths import measure as lp
from model.candidate_laws.reciprocal_seam.openwave.row_27.source_optical_triangle import measure as triangle

HERE = Path(__file__).resolve().parent
MAP = HERE / "source-map.json"
OUT = HERE / "law-replay.json"
LOADS = (0, 1, 1, 1, 1, 1, 2)
KAPPA = 8
ORIENTATIONS = tuple(product(range(2), repeat=2))
STEP = pi / 24


def require(condition, message):
    if not condition:
        raise ValueError(message)


def compact(value):
    return json.dumps(value, separators=(",", ":"))


def digest(value):
    return sha256(compact(value).encode()).hexdigest()


def text(x):
    return str(Q(x))


def number(x):
    return round(float(x), 12) + 0.0


def setting(design):
    """The archived aperture, the roles of the source and its neighbour function."""
    sample = json.loads(lp.SAMPLE.read_bytes())
    faces, edges, mouths, _, _ = lp.geometry(sample)
    chart, _, _ = triangle.charts(json.loads(triangle.shell.SAMPLE.read_bytes()))
    info = json.loads(triangle.INFO.read_bytes())["level202"]

    def at(u):
        return dict.fromkeys(chart[u].values())

    require(pc.booking(info["roles"]) == [tuple(p) for p in design["schedule"]], "the replay differs from the source map")
    donors = info["charge_matched_reference"]["positive_charge_owners"]
    require(donors == design["charge_references"] and info["roles"][2] == design["guard"], "the replay differs from the source map")
    # The owning package selects the same reservoir and route for its eight-unit switch.
    work, _ = res.experiment(info, at, pc.booking(info["roles"]), pc.neighbourhood(design["guard"], at, 8))
    (arm,) = [r for r in work["reservoirs"] if r["reservoir_degree"] == 2]
    hops = list(zip(arm["route"], arm["route"][1:]))
    require([list(p) for p in [*hops, *reversed(hops[:-1])]] == design["tour"], "the replay differs from the source map")
    require(arm["reservoir"] == design["reservoir"] and arm["total_work"] == "8", "the replay differs from the source map")
    return sample, faces, edges, mouths, at, pc.booking(info["roles"]), donors


def canonical(key):
    stocks, field, collars = key
    return compact([[list(p) for p in stocks], [[list(e), int(f)] for e, f in field], [list(c) for c in collars]])


def wave_digest(wave):
    return digest(sorted([canonical(key), text(amp)] for key, amp in wave.items()))


def stock(key, owner):
    return dict(key[0]).get(owner, 4)


def swapped(key, a, b):
    ((image, _),) = res.update(key, a, b, res.exchange)
    return image


def meter(wave, at):
    budget = res.energy(wave, at)
    touched = {u for stocks, _, _ in wave for u, _ in stocks}
    bonds = {res.edge(u, v) for u in touched for v in at(u)}
    return {"bonds": len(bonds), **{k: text(budget[k]) for k in ("electric", "load", "exchange")}}


def dwell(wave, bond, theta, detuning=0.0):
    """Evolve under KAPPA * contrast^2 + (1 - S)/2 + d * (prepared word) on the two words of one bond."""
    a, b = bond
    result = Counter()
    for key, amp in wave.items():
        contrast = (LOADS[stock(key, a)] - LOADS[stock(key, b)]) ** 2
        image = swapped(key, a, b)
        if image == key:
            result[key] += amp * np.exp(-1j * theta * (KAPPA * contrast + detuning))
            continue
        h = np.array([[KAPPA * contrast + 0.5 + detuning, -0.5], [-0.5, KAPPA * contrast + 0.5]])
        u = expm(-1j * theta * h)
        result[key] += amp * u[0, 0]
        result[image] += amp * u[1, 0]
    return result


def hand_visit(wave, bond, theta, detuning=0.0):
    after = dwell({k: complex(v) for k, v in wave.items()}, bond, theta, detuning)
    stocks = [0.0] * 7
    overlap = 0.0
    for key, amp in after.items():
        stocks[stock(key, bond[0])] += abs(amp) ** 2
        overlap += (amp.conjugate() * after.get(swapped(key, *bond), 0)).real
    require(abs(sum(stocks) - 1) < 1e-12, "the replay differs from the source map")
    return {"stock": [number(x) for x in stocks],
            "parity": {"odd": number((1 - overlap) / 2), "even": number((1 + overlap) / 2), "refused": 0}}


def hands(wave, design):
    return [{"bond": bond, "visits": [{"landmark": n, **hand_visit(wave, bond, n * STEP)} for n in design["visits_landmarks"]]}
            for bond in design["hand_bonds"]]


def field_of(key, edges, faces, extra=()):
    chart = set(edges)
    field = ElectricField(edges, {e: f for e, f in key[1] if e in chart}, faces=faces)
    for a, b, value in extra:
        field._put(a, b, field.read(a, b) + value)
    return field


def echo(key, target, wait, edges, faces, heads, horizon):
    blank, mark, off = (field_of(key, edges, faces) for _ in range(3))
    u, v = heads[0]
    for field in (mark, off):
        field.apply_term(u, v, swap_term(stock(key, u), stock(key, v), field.read(u, v)))
    hit = returned = None
    outward, back = [], None
    for t in range(horizon + 1):
        if hit is None:
            outward.append([text(mark.read(*h) - blank.read(*h)) for h in heads])
        a, b = heads[target]
        if hit is None and mark.read(a, b) != blank.read(a, b):
            hit = t
        if hit is not None and t == hit + wait:
            mark.apply_term(a, b, swap_term(stock(key, a), stock(key, b), mark.read(a, b)))
        back = mark.read(u, v) - off.read(u, v)
        if returned is None and back:
            returned = t
            break
        for field in (blank, mark, off):
            field.step()
    return {"hit": hit, "returned": returned, "first_return": text(back), "outward": outward}


def light(key, edges, faces, design):
    args = edges, faces, [tuple(h) for h in design["signal_contacts"]], design["horizon_updates"]
    return {"far": echo(key, 2, 0, *args), "near": echo(key, 1, 0, *args), "near_held": echo(key, 1, 1, *args)}


def tag(key, edges, faces, mouths, design, hold=0):
    guard = design["guard"]
    launch, contact = (tuple(p) for p in (design["tag"]["launch"], design["tag"]["contact"]))
    heads = [tuple(h) for h in design["signal_contacts"]]
    sent = swap_term(6, stock(key, launch[1]))
    require((sent.left, sent.right, sent.flux) == (4, 6, 3), "the replay differs from the source map")
    (quiet,) = repair_terms(stock(key, guard), stock(key, contact[1]))
    require(quiet.flux == 0, "the replay differs from the source map")
    currents = Counter()
    for term in repair_terms(stock(key, guard), sent.right):
        currents[int(term.flux)] += Q(term.amplitude) ** 2
    rows = []
    for current, probability in sorted(currents.items()):
        field = ElectricField(edges, {launch: 3}, faces=faces)
        far = ports = None
        for t in range(7):
            if t == hold and current:
                field._put(*contact, field.read(*contact) + current)
            if far is None and field.read(*heads[2]):
                far = [t, text(field.read(*heads[2]))]
            if t == 1:
                ports = [text(field.read(*m)) for m in mouths]
            field.step()
        rows.append({"current": current, "probability": text(probability), "far_first": far[0],
                     "far_reading": far[1], "sender_ports_at_1": ports})
    return rows


def response_tables(edges, faces, heads, fields):
    """The response of the three contacts per unit of launched charge, on seeded prepared fields."""
    state = 0x27C0FFEE
    tables = set()
    for k in range(fields + 1):
        initial = {}
        if k:
            for e in edges:
                state = (state * 1664525 + 1013904223) % 2**32
                initial[e] = state % 13 - 6
        table = []
        for j, head in enumerate(heads):
            for charge in (-3, -1, 1, 3):
                blank = ElectricField(edges, initial, faces=faces)
                mark = ElectricField(edges, initial, faces=faces)
                for _ in range(3):
                    blank.step()
                    mark.step()
                mark._put(*head, mark.read(*head) + charge)
                rows = []
                for _ in range(7):
                    rows.append([text((mark.read(*h) - blank.read(*h)) / charge) for h in heads])
                    blank.step()
                    mark.step()
                table.append([j, charge, rows])
        tables.add(compact(table))
    return tables


def exchange_table():
    table = []
    for a, b in product(range(7), repeat=2):
        term = swap_term(a, b, 0)
        back = swap_term(term.left, term.right, term.flux)
        require((term.left, term.right, back.left, back.right, back.flux) == (b, a, a, b, 0), "the replay differs from the source map")
        require(term.flux == CHARGE_THIRDS[b] - CHARGE_THIRDS[a], "an exchange does not carry the charge difference")
        table.append([a, b, int(term.flux), 0 if a == b else 1])
    return table


def stencil(wave, design, grid):
    y, w = design["tag"]["launch"]
    probe = Counter()
    for (stocks, field, collars), amp in wave.items():
        probe[res.seal(dict(stocks) | {w: 0}, dict(field), collars)] += complex(amp)
    values = []
    for fraction in grid:
        end = dwell(dwell(dwell(probe, (y, w), pi / 3), (w, design["guard"]), fraction * pi), (y, w), 2 * pi - pi / 3)
        values.append(number(sum(abs(amp) ** 2 for key, amp in end.items() if key in probe)))
    return values


def replay(acquired=None):
    acquired = acquired or json.loads(MAP.read_bytes())
    design = acquired["design"]
    sample, faces, edges, mouths, at, schedule, donors = setting(design)
    require(sample["release"] == acquired["release"] and sample["manifests_sha256"] == acquired["manifests_sha256"], "the replay differs from the source map")
    require([list(f) for f in faces] == acquired["aperture"]["faces"] and len(edges) == acquired["aperture"]["seams"], "the replay differs from the source map")
    require([list(m) for m in mouths] == acquired["aperture"]["sender_ports"], "the replay differs from the source map")
    heads = [tuple(h) for h in design["signal_contacts"]]
    transcripts, branches, arms = set(), 0, {}
    for signs in ORIENTATIONS:
        reference = res.opening(schedule, donors, at, signs, design["reservoir"])
        moved = reference
        for pair in design["tour"]:
            moved = res.stroke(moved, tuple(pair), res.exchange)
        for name, wave in (("reference", reference), ("source", moved)):
            for key in wave:
                transcripts.add(compact(light(key, edges, faces, design)))
                branches += 1
            (tags,) = {compact(tag(key, edges, faces, mouths, design)) for key in wave}
            (held,) = {compact(tag(key, edges, faces, mouths, design, 1)) for key in wave}
            pairs, links = [], []
            for a, b in design["hand_bonds"]:
                table = Counter()
                for key, amp in wave.items():
                    table[f"{stock(key, a)},{stock(key, b)}"] += amp**2
                pairs.append({k: text(v) for k, v in sorted(table.items())})
            for a, b in design["births"]:
                table = Counter()
                for key, amp in wave.items():
                    table[str(dict(key[1]).get(res.edge(a, b), 0))] += amp**2
                links.append({k: text(v) for k, v in sorted(table.items())})
            arms[f"{signs[0]},{signs[1]}|{name}"] = {
                "wave_sha256": wave_digest(wave), "energy": meter(wave, at), "pair_stocks": pairs,
                "birth_link_values": links, "hands": hands(wave, design), "tag": json.loads(tags),
                "tag_held_one_update": json.loads(held), "wave": wave}
    compared = {"arms": 0, "hand_readings": 0, "largest_hand_difference": 0.0}
    for name, arm in arms.items():
        mine, theirs = {k: v for k, v in arm.items() if k not in ("wave", "hands")}, acquired["arms"][name]
        require(mine == {k: theirs[k] for k in mine}, name)
        for hand, other in zip(arm["hands"], theirs["hands"], strict=True):
            require(hand["bond"] == other["bond"], "the replay differs from the source map")
            for visit, seen in zip(hand["visits"], other["visits"], strict=True):
                values = [*visit["stock"], visit["parity"]["odd"], visit["parity"]["even"]]
                others = [*seen["stock"], seen["parity"]["odd"], seen["parity"]["even"]]
                worst = max(abs(x - y) for x, y in zip(values, others, strict=True))
                require(visit["landmark"] == seen["landmark"] and worst < 1e-11, f"{name}: a hand reading differs")
                compared["hand_readings"] += len(values)
                compared["largest_hand_difference"] = max(compared["largest_hand_difference"], worst)
        compared["arms"] += 1
    require(compared["arms"] == len(acquired["arms"]) == 8, "the replay differs from the source map")
    (transcript,) = transcripts
    require(json.loads(transcript) == acquired["light"]["transcript"] and branches == acquired["light"]["branches_compared"], "the replay differs from the source map")
    table = exchange_table()
    require(digest(table) == acquired["exchange_involution"]["table_sha256"] and len(table) == 49, "the replay differs from the source map")
    (response,) = response_tables(edges, faces, heads, acquired["superposition"]["prepared_fields"] - 1)
    require(sha256(response.encode()).hexdigest() == acquired["superposition"]["table_sha256"], "the replay differs from the source map")
    # The owning package's receipt holds the same echoes, tag branches and source contrast.
    owned = json.loads(lp.OUT.read_bytes())["source"]
    require(owned["conditional_local_replies"] == [[1, 0, 6, 12], [2, 0, 3, 6], [1, 1, 6, 13]], "the replay differs from the source map")
    require(owned["launched_material_scattering"]["probabilities_with_launch"] == {"0": {"0": "1"}, "1": {"-3": "1/2", "0": "1/2"}}, "the replay differs from the source map")
    require([b["far_first"] for b in owned["launched_material_scattering"]["branch_readings"]] == [4, 3], "the replay differs from the source map")
    require({tuple(r[1:]) for r in owned["source_work_before_launch_after_launch_at_receipt_after_reply"]} == {("8",) * 4}, "the replay differs from the source map")
    # The electric loop and the load interferometer.
    loop = acquired["electric_loop"]
    face = next(f for f in faces if any(res.edge(a, b) == res.edge(design["tour"][0][1], design["guard"]) for a, b in lp.sides(f)))
    require(list(face) == loop["face"], "the replay differs from the source map")
    wave = arms["1,1|reference"]["wave"]
    change, far = Q(0), set()
    for key, amp in wave.items():
        extra = [(a, b, 3) for a, b in lp.sides(face)]
        looped = dict(key[1])
        for a, b, value in extra:
            looped[res.edge(a, b)] = looped.get(res.edge(a, b), 0) + (value if a < b else -value)
        change += amp**2 * (sum(Q(v * v, 2) for v in looped.values()) - sum(Q(v * v, 2) for _, v in key[1]))
        plain, kicked = field_of(key, edges, faces), field_of(key, edges, faces, extra)
        worst = Q(0)
        for _ in range(design["horizon_updates"] + 1):
            worst = max(worst, abs(kicked.read(*heads[2]) - plain.read(*heads[2])))
            plain.step()
            kicked.step()
        far.add(number(worst))
        marked = (stocks := key[0], tuple(sorted((e, f) for e, f in looped.items() if f)), key[2])
        require(compact(light(marked, edges, faces, design)) == transcript, "the replay differs from the source map")
    require(text(change) == loop["energy_change"], "the replay differs from the source map")
    require(abs(max(far) - loop["largest_change_of_far_absolute_reading"]) < 1e-9
            and abs(min(far) - loop["least_change_of_far_absolute_reading"]) < 1e-9, "the far reading of the loop differs")
    grid = acquired["load_interferometer"]["dwell_over_pi"]
    worst = 0.0
    for name, values in acquired["load_interferometer"]["return_probability"].items():
        mine = stencil(arms[name]["wave"], design, grid)
        worst = max(worst, max(abs(x - y) for x, y in zip(mine, values, strict=True)))
    require(worst < 1e-11, "the replay differs from the source map")
    # The closed form of the stencil: the load gain enters as the phase KAPPA * theta between two words.
    for arm in ("reference", "source"):
        for fraction, value in zip(grid, acquired["load_interferometer"]["return_probability"]["1,1|" + arm], strict=True):
            theta = fraction * pi
            turn = complex(cos(KAPPA * theta), -sin(KAPPA * theta))
            even = (1 + complex(cos(theta), -sin(theta))) / 2
            closed = abs(even) ** 2 * abs(0.75 * turn + 0.25) ** 2 if arm == "reference" else abs(0.75 + 0.25 * turn * even) ** 2
            require(abs(closed - value) < 1e-11, "the replay differs from the source map")
    return {
        "schema": "oph.row27.common-retiming.law-replay.v1",
        "source_map_sha256": sha256(MAP.read_bytes()).hexdigest(),
        "archived_enrollment_sha256": sha256(lp.SAMPLE.read_bytes()).hexdigest(),
        "faces": len(faces), "seams": len(edges),
        "arms_reproduced": compared["arms"], "wave_digests_compared": compared["arms"],
        "load_meter_reference_to_source": sorted({(a["energy"]["load"], arms[n.replace("reference", "source")]["energy"]["load"])
                                                  for n, a in arms.items() if n.endswith("reference")}),
        "hand_readings_compared": compared["hand_readings"], "hand_readings_within": 1e-11,
        "light_branches": branches, "distinct_light_transcripts": len(transcripts),
        "exchange_pairs": len(table), "response_tables": 1,
        "owning_receipt": "row_27/localized_paths/readings.json", "owning_receipt_sha256": sha256(lp.OUT.read_bytes()).hexdigest(),
        "electric_loop_energy_change": text(change), "load_interferometer_within": 1e-11,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--verify", action="store_true")
    options = parser.parse_args()
    receipt = json.dumps(replay(), indent=1) + "\n"
    if options.write:
        OUT.write_text(receipt, encoding="utf-8", newline="\n")
    else:
        require(OUT.read_text(encoding="utf-8") == receipt, "law-replay.json differs from the replay")
    print("Replayed the source map on the registered Python law: eight arms, 128 light branches, 49 exchanges.")

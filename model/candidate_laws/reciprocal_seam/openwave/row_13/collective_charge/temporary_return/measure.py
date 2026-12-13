"""Exact response census and chronological reader replay for the v3 return."""

from argparse import ArgumentParser
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import asin, factorial, isfinite, lcm, pi, sin, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from sympy import Matrix

from ..... import electric
from ....row_04.quantum_flight.launch import Field, H, K
from ....row_23.source_scale.study import run as source_scale
from ....row_29.forced_step.forced_step import archive, potential_field, sphere_chart
from ..measure import allowance, assignments, old
from ..private_cut.measure import boundary
from . import reader

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
RESULT = HERE / "result.json"
CHRONOLOGY_TOLERANCE = Decimal("2e-12")
TIPS = tuple(sorted(old.TIPS))
CONTACTS = tuple(old.BIRTH)
CLOCK = {"earlier": [131, 132], "primary": 133, "joint": [131, 262, 394],
         "deadline": 131, "writes": "after completed counts, before readout"}
AGES = (131, 132, 133, 262, 394)
WINDOWS = ((0, 131), (16, 17), (65, 108), (130, 131), (70, 70))
PILOT = "dfc128aa8560bb60f731b6cbb108ab54797087cd"
BASE = "c55a7cd06910ad65ba393adc13cf6447b73e047e"
PINS = {
    "SPEC.md": "2ad70fc0230d88d299fde295ea3cdc0b0e8025b3179d5d76ab1ac978c8ab0551",
    "electric.py": "990a421bad592d30eed5459e770b384b2e7720faafda13c3e87ad98f4c3de76d",
    "runs/manifest.json": "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a",
    "runs/level1-seed2026120113.npz": "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e",
    "openwave/premises/field_directions/level1-chart.json": "bd804c7a081abc1bf808a2b3a513303912a2ec859ff1993a3d6dd061bd5628b2",
    "openwave/row_13/collective_charge/private_cut/result.json": "38467c1437a887758959774b851d308993a7beda1c15909fab289238ecf2f81c",
    "openwave/row_23/source_scale/result.json": "345fc015bd6bde98251aad24dc22a297cde53964ccbd6caf148400715bd946fe",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest_inputs():
    actual = {name: sha256((ROOT / name).read_bytes()).hexdigest() for name in PINS}
    require(actual == PINS, "Pinned v3 inputs have drifted")
    parent = json.loads((HERE.parent / "private_cut/result.json").read_bytes())
    return {"integration": BASE, "pilot": PILOT, "verified_bytes": actual,
            "source_manifest_inherited_from_private_cut": parent["manifest_sha256"],
            "release": parent["release"], "seed": parent["seed"],
            "collider_archive": "2953f43850cf3ccc27a5a48e2ecbc9d5abbc2d49",
            "openwave_main": "97a9d53da034414ddb7b8cc43d15f5793e7b7114"}


def geometry():
    chart = sphere_chart("1", "c2", *archive(1))
    c = np.zeros((len(chart.seams), chart.faces), dtype=int)
    for f, column in enumerate(chart.curl):
        for i, value in column.items():
            c[i, f] = value
    d = np.zeros((len(chart.owners), len(chart.seams)), dtype=int)
    for i, (a, b) in enumerate(chart.seams):
        d[a, i], d[b, i] = 1, -1
    require(not np.any(d @ c) and not np.any(c.sum(axis=1)), "Signed incidence or zero mode")
    require((len(chart.owners), len(chart.seams), chart.faces) == (80, 105, 27),
            "Wrong enrolled component")
    require(Matrix(c).rank() == 26 and sum(chart.areas) == 40, "Face quotient or area")
    require(H == 1/3 and K == 18, "Wrong law units")
    return chart, c, d


def charge(stocks):
    return [electric.CHARGE_THIRDS[v] for v in stocks]


def preparation(chart):
    graph = nx.Graph(chart.seams)
    _, words = old.strict(graph, CONTACTS, TIPS)
    cuts, cut = boundary(graph)
    region = set(TIPS).union(*CONTACTS)
    exits = [tuple(edge) for edge in cut if edge[0] in TIPS]
    initial = [int(i in TIPS) for i in chart.owners]
    for a, _ in CONTACTS:
        initial[a] = electric.DOUBLE
    openings = {}
    for a, b in CONTACTS:
        terms = electric.repair_terms(initial[a], initial[b])
        require(sum(abs(w.amplitude)**2 for w in terms) == 1, "Opening normalization")
        openings[a, b] = terms
    reference = assignments(graph, list(TIPS))
    admissible = {}
    for a, b in exits:
        changed = sorted((set(TIPS) - {a}) | {b})
        labels = assignments(graph, changed)
        occupied_labels = []
        for word in words.values():
            moved, j = exchange(word, (a, b))
            back, inverse = exchange(moved, (b, a), j)
            require(back == word and inverse == -j and sorted(word) == sorted(moved),
                    "Exchange inverse or inventory")
            require(sum(charge(moved)[i] for i in region) == -1, "Missing regional outflow")
            holders = {i for i, v in enumerate(moved) if v in (4, 5)}
            occupied = [groups for groups in labels if all(w in holders for w, _, _ in groups)]
            occupied_labels.append(occupied)
        original_lost = not any(grouping in reference for word in occupied_labels
                                for grouping in word)
        admissible[a, b] = {"graph_assignments": labels, "by_word": occupied_labels,
                            "original_assignment_lost": original_lost,
                            "all_groups_lost": not any(occupied_labels)}
    return initial, openings, words, cuts, cut, exits, reference, admissible


def exchange(word, move, flux=0):
    a, b = move
    x, y = sorted(move)
    require(word[a] in (1, 2, 3) and word[b] == 0, "Move is outside colour-vacancy domain")
    w = electric.swap_term(word[x], word[y], flux)
    j = w.flux - w.prior_flux
    require(j == (-1 if a < b else 1) and w.collar is None and w.amplitude == 1,
            "Unexpected native current, collar or swap phase")
    moved = word.copy()
    moved[x], moved[y] = w.left, w.right
    return moved, j


def impulse_tables(chart, exits):
    corners = [int(6 * a) for a in chart.areas]
    m = lcm(*(3 * f for f in corners))
    matrix = [{i: 2 * m} for i in range(len(chart.seams))]
    normalized = [dict() for _ in chart.seams]
    for c, face in zip(corners, chart.curl, strict=True):
        require(m % (3 * c) == 0, "Nonintegral recurrence scale")
        for i, a in face.items():
            for j, b in face.items():
                k = 2 * m // (3 * c) * a * b
                matrix[i][j] = matrix[i].get(j, 0) - k
                normalized[i][j] = normalized[i].get(j, 0) + k
    anchor, anchor_receiver = (78, 20), (9, 37)
    last = max(AGES)
    scales = [1] + [m**(last - j) for j in range(1, last + 1)]
    denominator = 18 * scales[1]
    a, b = (chart.index[e] for e in CONTACTS)

    def column(move):
        index = chart.index[tuple(sorted(move))]
        old_sample = [0] * len(matrix)
        sample = old_sample.copy()
        sample[index] = -1 if move[0] < move[1] else 1
        values = [tuple(old_sample[i] for i in (a, b))] if move != anchor else [(0,)]
        read = (a, b) if move != anchor else (chart.index[anchor_receiver],)
        for j in range(1, last + 1):
            values.append(tuple(-sample[i] * scales[j] for i in read))
            if j < last:
                old_sample, sample = sample, [
                    sum(w * sample[k] for k, w in row.items()) - m * m * v
                    for row, v in zip(matrix, old_sample, strict=True)
                ]
        return values

    visitor = column(anchor)
    signed_anchor = [F(visitor[n][0], denominator) for n in (1, 2)]
    live = source_scale()
    require(live["visitor_contact"] == list(anchor) and live["contact"] == list(anchor_receiver),
            "Unexpected OW-23 source or receiver")
    require(max(abs(live["tests"][n]["observed"] / live["unit"] - float(v))
                for n, v in zip((1, 2), signed_anchor, strict=True)) <= 1e-12,
            "OW-23 signed anchor mismatch")

    checks = []
    for src, dst in [((10, 11), (6, 20)), ((41, 61), CONTACTS[0]), ((41, 61), CONTACTS[1])]:
        i, j = chart.index[dst], chart.index[src]
        paths = [[list(chart.seams[k]), str(value)] for k, left in normalized[i].items()
                 if (value := F(left * normalized[j].get(k, 0), m*m))]
        checks.append({"source": src, "reader": dst,
                       "L": str(F(normalized[i].get(j, 0), m)),
                       "L_squared": str(sum((F(value) for _, value in paths), F(0))),
                       "paths": sorted(paths)})
    return {move: column(move) for move in exits}, m, denominator, {
        "one_move": list(map(str, signed_anchor)), "geometry": checks,
    }


def difference(samples, n, s, r):
    return tuple(x - y for x, y in zip(samples[n-s], samples[n-r], strict=True))


def signature(move, s, r, shifts):
    return (",".join(map(str, (*move, s, r))) + ":" +
            ",".join(format(v, "x") for pair in shifts for v in pair) + "\n").encode("ascii")


def census(tables, den, admissible, stream=None):
    keys = [str(n) for n in AGES] + ["joint", "lost", "survives"]
    minima = dict.fromkeys(keys)
    ties = {key: [] for key in keys}
    zeros = {str(n): [] for n in AGES}
    per_exit = []
    wrap = 0
    digest = sha256()

    def include(key, gap, identity, shifts):
        if minima[key] is None or gap < minima[key]:
            minima[key] = gap
            ties[key].clear()
        if gap == minima[key]:
            ties[key].append({"case": identity, "shifts_A_B": [
                list(map(str, (F(v, den) for v in p))) for p in shifts]})

    total = 0
    for move, samples in tables.items():
        local = [0] * len(AGES)
        count = 0
        subset = "lost" if admissible[move]["all_groups_lost"] else "survives"
        for s in range(CLOCK["deadline"]):
            for r in range(s + 1, CLOCK["deadline"] + 1):
                count += 1
                identity = [*move, s, r]
                shifts = [difference(samples, n, s, r) for n in AGES]
                line = signature(move, s, r, shifts)
                digest.update(line)
                if stream is not None:
                    stream.write(line)
                gaps = [sum(map(abs, p)) for p in shifts]
                wrap = max(wrap, *gaps)
                for k, (n, gap, pair) in enumerate(zip(AGES, gaps, shifts, strict=True)):
                    include(str(n), gap, identity, [pair])
                    if not gap:
                        zeros[str(n)].append(identity)
                        local[k] += 1
                include("joint", max(gaps[0], gaps[3], gaps[4]), identity,
                        [shifts[k] for k in (0, 3, 4)])
                include(subset, gaps[2], identity, [shifts[2]])
        total += count
        per_exit.append({"move": move, "windows": count, "zeros": local, "subset": subset})
    require(wrap < 3 * den, "Principal-angle wrap requires a circular comparison")
    return {"count": total, "per_exit": per_exit, "zero_cases": zeros,
            "extrema": {key: {"min": str(F(minima[key], den)), "ties": ties[key]}
                        for key in keys if minima[key] is not None},
            "wrap_max": str(F(wrap, den)), "ordered_sha256": digest.hexdigest(),
            "format": "ASCII LF x,y,s,r:signed lowercase hex A,B by age, commas only",
            "ages": AGES, "denominator": str(den)}


def pair_values(z):
    return rounded((z.real, z.imag))


def rounded(values):
    samples = [round(float(v), 12) for v in values]
    require(all(map(isfinite, samples)), "Non-finite measurement")
    return [v or 0.0 for v in samples]


def decode_raw(grid, bank):
    return {tuple(row["mask"]): row["means"] for row in bank[grid]}


class Chronology:
    """Apply the two ordered openings, booked writes, rotations and readback."""

    def __init__(self, chart, c, d, initial, openings, words, cut):
        self.chart = chart
        self.field = Field(c, chart.areas, chart.seams, 1)
        self.d = d
        self.cut = cut
        self.words = dict(sorted(words.items()))
        self.openings = openings
        self.initial = initial
        self.background = np.array(potential_field(chart, dict(enumerate(charge(initial)))), float)
        reduced = d[:-1]
        self.stationary = reduced.T @ np.linalg.solve(reduced @ reduced.T, reduced)
        self.contacts = [chart.index[e] for e in CONTACTS]
        self.transfer_weights = {}
        for ket in self.words:
            weight = F(1)
            for bit, edge in zip(ket, CONTACTS, strict=True):
                terms = openings[edge]
                left = {w.collar: w.amplitude for w in terms if (w.left == 4) == bit}
                right = {w.collar: w.amplitude for w in terms if (w.left == 4) != bit}
                require(left.keys() == right.keys() and len(left) == 2, "Unpaired opening collars")
                cross = [left[collar] * right[collar] for collar in left]
                require(all(x == -F(1, 4) for x in cross), "Uncalibrated local exchange sign")
                # Each local dressed X contributes the minus from its opening convention.
                weight *= -sum(cross)
            self.transfer_weights[ket] = float(weight)

    def kick(self, state, j):
        shift = self.field.write[:, j[0]] * j[1]
        z, e, phase = state
        return z + shift, e + self.stationary[:, j[0]] * j[1], phase + np.vdot(z, shift).imag

    def wait(self, state, n, identity):
        z, e, phase = state
        if identity:
            return state
        return z * self.field.phase**n, e, phase - n * (e @ e) / 108

    def arm(self, bits, order, move, n, s, r, identity, erase):
        state = (np.zeros_like(self.field.phase), self.background.copy(), 0.)
        word = self.initial.copy()
        for k in order:
            edge = CONTACTS[k]
            candidates = [term for term in self.openings[edge] if (term.left == 4) == bits[k]]
            require(len(candidates) == 2 and len({w.collar for w in candidates}) == 2,
                    "Opening collar alternatives")
            # The terminal inverse uses each retained collar and conjugates its sign.
            term = candidates[0]
            a, b = edge
            word[a], word[b] = term.left, term.right
            state = self.kick(state, (self.contacts[k], term.flux))
        require(word == self.words[bits], "Opening chronology differs from native word")
        if move is None:
            return word, self.wait(state, n, identity)
        i = self.chart.index[tuple(sorted(move))]
        state = self.wait(state, s, identity)
        word, j = exchange(word, move)
        state = self.kick(state, (i, j))
        if r is None:
            return word, self.wait(state, n-s, identity)
        state = self.wait(state, r-s, identity)
        word, j = exchange(word, move[::-1])
        state = self.kick(state, (i, j))
        if erase:
            # Invert the second write, the intervening free unitary and the first write.
            word, undo = exchange(word, move)
            state = self.kick(state, (i, undo))
            state = self.wait(state, s-r, identity)
            word, undo = exchange(word, move[::-1])
            state = self.kick(state, (i, undo))
            return word, self.wait(state, n-s, identity)
        return word, self.wait(state, n-r, identity)

    def products(self, move, n, s=0, r=0, *, order=(0, 1), identity=False, erase=False):
        arms = {b: self.arm(b, order, move, n, s, r, identity, erase) for b in self.words}
        gates = {}
        for b, (word, (z, e, _)) in arms.items():
            field = e + 2 * self.field.field @ z.real
            require(max(abs(self.d @ field - charge(word))) < 1e-10, "Gauss or material mismatch")
            outward = [self.chart.reading(field, a, b) for a, b in self.cut]
            contacts = [[word[a], word[b]] for a, b in CONTACTS]
            good = reader.accepted(contacts, outward, 1e-10)
            gates[b] = (bool(good), contacts, rounded(outward))
            if move is None or r is not None:
                require(word == self.words[b] and good, "Return failed terminal checks")

        def transfer(ket, bra):
            if not (gates[ket][0] and gates[bra][0]):
                return 0j
            _, state = arms[ket]
            for i, bit in enumerate(ket):
                state = self.kick(state, (self.contacts[i], 3 * (bra[i]-bit)))
            z, e, phase = state
            t, g, ref = arms[bra][1]
            require(max(abs(e-g)) < 1e-10, "Dressed stationary sectors fail to coincide")
            return np.exp(1j * (phase-ref + np.vdot(t, z).imag) - np.vdot(z-t, z-t).real / 2)

        overlaps = {ket: transfer(ket, tuple(1-b for b in ket)) for ket in self.words}

        def products_at(a, b):
            values = []
            for p in reader.PRODUCTS:
                value = 0j
                for ket, overlap in overlaps.items():
                    angle = sum((2*k-1)*j for k, j in zip(ket, (a, b), strict=True)) * pi/12
                    pauli = np.prod([(-1j if k else 1j) if axis == "Y" else 1
                                     for k, axis in zip(ket, p, strict=True)])
                    value += overlap * np.exp(1j * angle) * pauli * self.transfer_weights[ket]
                require(abs(value.imag) < 1e-10, "Product is not real")
                values.append(value.real)
            return values

        banks = {grid: {m: products_at(*m) for m in reader.settings(grid)}
                 for grid in ("eight", "nine")}
        return banks, gates


def raw_records(banks):
    return {grid: [{"mask": mask, "means": rounded(values)} for mask, values in bank.items()]
            for grid, bank in banks.items()}


def chronological(chart, c, d, initial, openings, words, cut, tables, den):
    replay = Chronology(chart, c, d, initial, openings, words, cut)
    maximum = grid_error = order_error = 0.
    retained = {}
    references = {n: replay.products(None, n)[0] for n in AGES}
    parent = json.loads((HERE.parent / "private_cut/result.json").read_bytes())
    original = next(row["raw"] for row in parent["records"] if row["count"] == 131)
    require(np.max(abs(np.subtract(list(references[131]["eight"].values()), original))) < 1e-10,
            "Reference differs from the private-cut baseline")
    late = (41, 61)
    mix = ((46, 49), (51, 49))
    joint = (46, 64)
    for move, n, (s, r) in product(tables, AGES, WINDOWS):
        banks, gates = replay.products(move, n, s, r)
        reversed_banks, _ = replay.products(move, n, s, r, order=(1, 0))
        shifts = np.array(difference(tables[move], n, s, r), dtype=object)
        a, b = [float(F(v, den)) for v in shifts]
        target = np.exp(1j * np.array([a+b, a-b]))
        recovered = {}
        for grid, bank in banks.items():
            z, blank, ratio = reader.compare(grid, bank, references[n][grid])
            reverse = reader.coefficients(grid, reversed_banks[grid])
            maximum = max(maximum, max(abs(ratio-target)))
            order_error = max(order_error, max(abs(reverse-z)))
            recovered[grid] = ratio
        grid_error = max(grid_error, max(abs(recovered["eight"] - recovered["nine"])))
        save = ((move in (late, *mix) and (s, r) == (130, 131) and n in (131, 132, 133))
                or (move == joint and (s, r) == (16, 17) and n in (131, 262, 394)))
        if save:
            z, blank, ratio = reader.compare("eight", banks["eight"], references[n]["eight"])
            key = ",".join(map(str, (*move, s, r, n)))
            retained[key] = {"products": raw_records(banks),
                             "gates": [{"word": bits, "accepted": x, "contacts": y, "outward": p}
                                       for bits, (x, y, p) in gates.items()],
                             "z": [pair_values(v) for v in z],
                             "reference_z": [pair_values(v) for v in blank],
                             "ratios": [pair_values(v) for v in ratio],
                             "contrasts": rounded(abs(z)), "angles": rounded(np.angle(ratio))}
    require(max(maximum, grid_error, order_error) < 1e-10, "Chronological reader mismatch")

    banks = [replay.products(move, 133, 130, 131)[0] for move in mix]
    mixture = {grid: {mask: np.mean([b[grid][mask] for b in banks], axis=0)
                       for mask in banks[0][grid]} for grid in banks[0]}
    _, _, ratio = reader.compare("eight", mixture["eight"], references[133]["eight"])
    a, b = [float(F(v, den)) for v in difference(tables[mix[0]], 133, 130, 131)]
    require(max(abs(ratio - np.cos([a+b, a-b]))) < 1e-10, "Complex mixture mismatch")

    missing, rejected = replay.products(late, 133, 130, None)
    require(not any(g[0] for g in rejected.values())
            and all(abs(sum(g[2])+1) < 1e-10 for g in rejected.values()),
            "Omitted return evades regional gate")
    require(not reader.accepted([[6, 0], [4, 5]], [0]*8), "Parity impostor passes")
    idle, _ = replay.products(None, 133, identity=True)
    no_dynamics, _ = replay.products(late, 133, 130, 131, identity=True)
    erase, _ = replay.products(late, 133, 130, 131, erase=True)
    for left, right in ((idle, no_dynamics), (erase, references[133])):
        require(all(max(abs(np.subtract(list(left[g].values()), list(right[g].values()))).flat)
                    < 1e-10 for g in left), "Reference control mismatch")

    # A mask-blind replacement with fixed products has no recovered harmonic.
    # A setting-aware supplier can replay the conditional products after disclosure.
    bank = banks[0]["eight"]
    fixed = {mask: bank[(0, 0)] for mask in bank}
    fixed_z = reader.coefficients("eight", fixed)
    leaked_z = reader.coefficients("eight", bank)
    require(max(abs(fixed_z)) < 1e-12 and min(abs(leaked_z)) > .82, "Mask disclosure control")
    return {
        "cases": len(tables)*len(AGES)*len(WINDOWS),
        "both_orders": True, "reference": {str(n): raw_records(bank) for n, bank in references.items()},
        "raw": retained, "max_ratio_error_upper": float(np.ceil(maximum*1e12)/1e12),
        "max_order_error_upper": float(np.ceil(order_error*1e12)/1e12),
        "max_grid_error_upper": float(np.ceil(grid_error*1e12)/1e12),
        "controls": {
            "mixture": {"raw": raw_records(mixture), "ratio": [pair_values(z) for z in ratio],
                        "contrast_loss": rounded(1-abs(ratio))},
            "omitted_return": {"rejected_words": len(rejected),
                               "boundary_sums": rounded([sum(g[2]) for g in rejected.values()]),
                               "raw": raw_records(missing)},
            "double_vacancy_rejected": True, "identity_dynamics": True,
            "complete_undo_reference": True, "same_count_sham_per_exit_and_appointment": True,
            "setting_aware": {"fixed": [pair_values(z) for z in fixed_z],
                              "disclosed": [pair_values(z) for z in leaked_z]},
        },
    }


def sine_lower(x):
    return sum((-1)**k * x**(2*k+1) / factorial(2*k+1) for k in range(4))


def norm_certificate(sign):
    masks = reader.settings("eight")
    nodes = [a for a, b in masks if (a-sign*b) % 24 == 0]
    pi_lower = F("3.14159265358979")
    total = F(0)
    for a in nodes:
        inverse_weight = F(1)
        for b in nodes:
            if a != b:
                distance = min((a-b) % 24, (b-a) % 24)
                inverse_weight *= 2*sine_lower(pi_lower*distance/24)
        total += 1/inverse_weight
    require(total < F(5, 4), "Unable to certify interpolation norm")
    return str(-(-total*10**6 // 1) / F(10**6))


def precision(c, chart, report):
    contacts = [chart.index[e] for e in CONTACTS]
    floors = []
    for sign in reader.SIGNS:
        x = allowance(c.astype(object), list(map(float, chart.areas)), contacts, sign)
        cubic = sum((-2*x)**k / factorial(k) for k in range(4))
        floors.append(F(cubic * 10**6 // 1, 10**6))
    estimates = {}
    for grid, bound in (("eight", 1.25), ("nine", 1.)):
        norms = abs(reader.weights(grid)).sum(axis=1)
        require(max(norms) < bound + 1e-14, "Weight norm exceeds budget")
        schedule = {}
        for key in ("133", "joint"):
            half = float(F(report["extrema"][key]["min"]) / 2)
            limit = min(float(m) for m in floors) * sin(half / 2) / (2 * sqrt(2) * bound)
            trial = np.floor(limit * .999 * 1e12) / 1e12
            # sqrt(8) < 2.828428 and the alternating sine polynomial bounds the exact threshold.
            exact_quarter_gap = F(report["extrema"][key]["min"]) / 4
            require(F(str(trial)) * F("2.828428") * F(str(bound)) <
                    min(floors) * sine_lower(exact_quarter_gap), "Uncertified precision budget")
            schedule[key] = {"threshold_radians": half, "sufficient_mean_error": trial,
                             "ratio_angle_error": 2 * asin(2 * sqrt(2) * bound * trial /
                                                            min(map(float, floors)))}
        estimates[grid] = {"norms": rounded(norms), "norm_bound": bound, "schedule": schedule,
                           "settings_per_arm_per_appointment": len(reader.settings(grid))*4}
    return {"modulus_floors": list(map(str, floors)), "budgets": estimates,
            "eight_norm_upper": [norm_certificate(sign) for sign in reader.SIGNS],
            "assumed_calibration_error_radians": 0, "assumed_ideal_gate_setting_and_clock": True}


def run(stream=None):
    inputs = digest_inputs()
    chart, c, d = geometry()
    initial, openings, words, cuts, cut, exits, groups, admissible = preparation(chart)
    tables, scale, den, diagnostics = impulse_tables(chart, exits)
    report = census(tables, den, admissible, stream)
    chronological_report = chronological(chart, c, d, initial, openings, words, cut, tables, den)
    signed = []
    for move in ((41, 61), (46, 49), (51, 49)):
        if move in tables:
            for n in (131, 132, 133):
                a, b = [F(v, den) for v in difference(tables[move], n, 130, 131)]
                signed.append({"case": [*move, 130, 131, n], "A_B": [str(a), str(b)],
                               "plus_minus": [str(a+b), str(a-b)]})
    return {
        "contract": {"law": "Reciprocal Seam v3", "chart": "c2", "level": 1, "observer": 0,
                     "clock": "paired c3/c6", "schedule": CLOCK, "h": "1/3", "kappa": 18,
                     "area": "native corners / 6", "step": ["magnetic flux", "electric"],
                     "swap": "ascending electric storage, unit amplitude, no collar change",
                     "return": "inverse link write only, radiation and work retained"},
        "inputs": inputs,
        "preparation": {"tips": TIPS, "contacts": CONTACTS, "words": list(words),
                        "cut": cut, "cuts": cuts, "groups": groups,
                        "opening_terms": [len(w) for w in openings.values()],
                        "initial_colour_filter": "729/15625", "initial_filter_failure": "14896/15625",
                        "per_word_given_filter": "1/4", "collars_retained_per_word": 4,
                        "fixed_holders_at_readout": True, "external_companion": 56},
        "grouping": [{"move": move, **info} for move, info in admissible.items()],
        "grouping_counts": {"original_assignment_lost": sum(
                                row["windows"] for row in report["per_exit"]
                                if admissible[row["move"]]["original_assignment_lost"]),
                            "all_assignments_lost": sum(row["windows"] for row in report["per_exit"]
                                                        if row["subset"] == "lost"),
                            "survives": sum(row["windows"] for row in report["per_exit"]
                                            if row["subset"] == "survives")},
        "scale": scale, "diagnostics": diagnostics, "census": report, "signed_witnesses": signed,
        "chronology": chronological_report, "precision": precision(c, chart, report),
        "origin": "computed means from archived enrolment, zero sampled or acquired detector trials",
    }


def encode(report):
    return json.dumps(report, indent=2, allow_nan=False) + "\n"


def is_chronological_measurement(path):
    """Identify numeric arrays of recorded measurements in the receipt."""
    match path:
        case (
            ("chronology", "reference", _, ("eight" | "nine"), int(), "means")
            | ("chronology", "raw", _, "products", ("eight" | "nine"), int(), "means")
            | ("chronology", "raw", _, "gates", int(), "outward")
            | ("chronology", "raw", _, ("z" | "reference_z" | "ratios" | "contrasts" | "angles"))
            | ("chronology", "controls", ("mixture" | "omitted_return"), "raw",
               ("eight" | "nine"), int(), "means")
            | ("chronology", "controls", "mixture", ("ratio" | "contrast_loss"))
            | ("chronology", "controls", "omitted_return", "boundary_sums")
            | ("chronology", "controls", "setting_aware", ("fixed" | "disclosed"))
        ):
            return True
    return False


def check_receipt(actual, recorded):
    """Compare receipt JSON using decimal values at the serialized precision."""
    def reject_constant(token):
        raise ValueError(f"Non-finite receipt value: {token}")

    def object_without_duplicates(pairs):
        obj = dict(pairs)
        require(len(obj) == len(pairs), "Duplicate receipt key")
        return obj

    def compare(value, expected, path=(), measurement=False):
        location = ".".join(map(str, path)) or "<root>"
        message = f"Returned excursion receipt drifted at {location}"
        require(type(value) is type(expected), message)
        if isinstance(value, dict):
            require(value.keys() == expected.keys(), message)
            for key, part in value.items():
                compare(part, expected[key], (*path, key))
        elif isinstance(value, list):
            require(len(value) == len(expected), message)
            measurement = measurement or is_chronological_measurement(path)
            for i, (part, target) in enumerate(zip(value, expected, strict=True)):
                compare(part, target, (*path, i), measurement)
        elif isinstance(value, Decimal):
            require(isfinite(value) and isfinite(expected), f"Non-finite value at {location}")
            # Decimal compares both spellings of zero equally. The tolerance is absolute.
            if measurement:
                require(abs(value - expected) <= CHRONOLOGY_TOLERANCE, message)
            else:
                require(value == expected, message)
        else:
            require(value == expected, message)

    options = dict(parse_float=Decimal, parse_constant=reject_constant,
                   object_pairs_hook=object_without_duplicates)
    compare(json.loads(actual, **options), json.loads(recorded, **options))


def main():
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--stream", type=Path, help="Deposit the full ordered cases at this path")
    args = parser.parse_args()
    if args.stream:
        with args.stream.open("xb") as file:
            run(file)
        return
    actual = encode(run())
    if args.write:
        temporary = RESULT.with_suffix(".json.tmp")
        temporary.write_bytes(actual.encode("utf-8"))
        temporary.replace(RESULT)
    else:
        try:
            check_receipt(actual, RESULT.read_bytes())
        except ValueError as error:
            parser.exit(1, f"{error}\n")
    print("Verified exact census and chronological reader comparisons")


if __name__ == "__main__":
    main()

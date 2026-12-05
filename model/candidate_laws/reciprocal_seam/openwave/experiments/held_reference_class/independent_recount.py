"""Independent recount: the terminal law from the reader text under seven declarations, and field-free sphere cuts.

Run from the RER root:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B \
        model/candidate_laws/reciprocal_seam/openwave/experiments/held_reference_class/independent_recount.py \
        --archive ARCHIVE

ARCHIVE is the `observations` folder of release 20261203-electric-seams-v1 (RUNS.md). The script shares no code with
reader_law.py, reader_law_numeric.py, sphere_arms.py or collider_arms.mjs.

Part A, one owner. The plus probability of the held-reference comparison is written from the text of
coupled/ELECTRIC_READERS.md ("Exact chart and flux calculation"):
    P+ = 1/2 + (1/25) sum over final seam sectors t of Im( conj(tr_t U) * sum over (i, k) in t of B_ik U_ki ),
where the joint amplitude of (returned stock k, reference i) is U_ki / sqrt 5, the sector t of a term is the final
reading of the home's seams, and tr_t U sums the diagonal entries of U in that sector. The receiver operations are
rebuilt in floating point from the registered frames (`current_epoch.oriented_cell_frames`), the registered words
(coupled/gauge/atomic-rechart.json) and the turn formula of the same text. A declaration names, for each level i of
the stock, the reading r_i of its held reference and the opening flux of the home off the booked seam and on it. The
booked round trip adds q_k - q_i on the booked seam. The registered derivation has one opening for all five levels.
The law is a function of the seam sectors alone: the declared reading of the reference enters only through the
opening flux that the declaration assigns to each level.

Part B, the complete Level 2 sphere. By the Gauss comparison the sum of the facing owners' readings on a closed cut
is the enclosed declared charge, so every count is recomputed as a sum of declared charges on the raw archive arrays
(rows.u8, electric.i8, neighbors.u32, checked against the run manifest), without a field. Weakened readers: the
data-half readings shuffled among the load-one homes, and every data-half reading set to +e/3. Constants of the held
reference: +e/3 and -e/3 at the two owners of the planted pair of sphere_arms.py, +e/3 at three homes, and one common
constant of +e/3 at every load-one home.
Writes independent-recount.json beside this file.
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import sys
from collections import Counter, deque
from pathlib import Path

import numpy as np

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

from model.candidate_laws.reciprocal_seam.coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES  # noqa: E402
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import TABLE_HASH  # noqa: E402
from model.experiments.joined_seam.current_epoch import oriented_cell_frames, probe_blades  # noqa: E402

LAW = ROOT / "model/candidate_laws/reciprocal_seam"
OUT = Path(__file__).resolve().parent / "independent-recount.json"
RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
LEVEL = 2
Q = (1, 1, 1, 0, -3)  # SPEC.md, Electric seams: three colour levels, upper weak, lower weak, in e/3
Z = np.exp(2j * np.pi / 60)
PLANTED = (161, 227)  # the two owners of the planted pair of sphere_arms.py


def sha(data):
    return hashlib.sha256(data).hexdigest()


def compact(obj):
    """Indented JSON with every list of numbers or short strings on one line."""
    text = json.dumps(obj, indent=1)
    return re.sub(r"\[\s+([-\w.,\s\"/]+?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text) + "\n"


# ---------------------------------------------------------------- part A: receiver operations, own construction
def operations():
    """All raw and corrected receiver operations U[chart, signed pulse, return arm], the blades and their names."""
    colour, weak = (np.array(frame.evalf(), dtype=float).T for frame in oriented_cell_frames())
    colour /= np.linalg.norm(colour, axis=1, keepdims=True)
    weak /= np.linalg.norm(weak, axis=1, keepdims=True)
    sigma = (np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex))
    colour_projector, weak_projector = [], []
    for v, w in zip(colour, weak, strict=True):
        x, y, z = v
        cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        p = np.zeros((5, 5), complex)
        p[:3, :3] = (np.eye(3) - np.outer(v, v) - 1j * cross) / 2
        q = np.zeros((5, 5), complex)
        q[3:, 3:] = (np.eye(2) + sum(component * matrix for component, matrix in zip(w, sigma, strict=True))) / 2
        assert np.allclose(p @ p, p) and np.allclose(q @ q, q)
        colour_projector.append(p)
        weak_projector.append(q)
    opposite = [int(np.argmin(np.abs(colour + v).sum(axis=1))) for v in colour]

    def turn(port, exponent):
        return np.eye(5) + (Z ** exponent - 1) * colour_projector[port] + (Z ** -exponent - 1) * weak_projector[port]

    entries = json.loads((LAW / "coupled/gauge/atomic-rechart.json").read_text())["port_maps_and_native_word_witnesses"]
    charts = []
    for entry in entries:
        word = min(entry["vertex_generator_words"], key=lambda w: (len(w), w))
        chart = np.eye(5, dtype=complex)
        for port in word:
            chart = turn(opposite[port], -12) @ turn(port, 12) @ chart
        charts += [chart, np.linalg.inv(chart)]
    pulses = [turn(t // 2, 5 if t % 2 == 0 else -5) for t in range(24)]
    ops = np.empty((120, 24, 2, 5, 5), complex)
    for c, chart in enumerate(charts):
        for t, pulse in enumerate(pulses):
            ops[c, t, 0] = pulse @ chart
            ops[c, t, 1] = np.linalg.inv(chart) @ ops[c, t, 0]
    blades = np.array([np.array(blade.evalf(), dtype=complex) for _, blade in probe_blades()])
    return ops, blades, [name for name, _ in probe_blades()]


def declarations(q):
    """Reference reading and opening flux of the home (off the booked seam, on it) for each level, in e/3."""
    zero = [0] * 5
    unit_on_lower_weak = [-q[i] + (3 if i == 4 else 0) for i in range(5)]
    return {
        "conjugate_reference": {
            "reference": [-x for x in q], "off": zero, "on": zero},
        "reference_reads_a_constant_of_the_home_minus_the_stock_constant_plus_one_third": {
            "reference": [1 - x for x in q], "off": [1] * 5, "on": zero},
        "reference_reads_a_constant_of_the_home_minus_the_stock_constant_minus_one_third": {
            "reference": [-1 - x for x in q], "off": [-1] * 5, "on": zero},
        "uncharged_reference_on_an_unbalanced_opening_common_to_all_levels": {
            "reference": zero, "off": zero, "on": zero},
        "uncharged_reference_balanced_flux_off_the_booked_seam": {
            "reference": zero, "off": list(q), "on": zero},
        "uncharged_reference_balanced_flux_on_the_booked_seam": {
            "reference": zero, "off": zero, "on": list(q)},
        "conjugate_reference_with_a_whole_unit_added_on_the_lower_weak_level": {
            "reference": unit_on_lower_weak, "off": [q[i] + unit_on_lower_weak[i] for i in range(5)], "on": zero},
    }


def sector_ids(q, off, on):
    """Sector of the term (reference level i, returned level k): final readings off and on the booked seam."""
    labels = {}
    return np.array([[labels.setdefault((off[i], on[i] + q[k] - q[i]), len(labels)) for k in range(5)]
                     for i in range(5)])


def plus(ops, blades, sectors):
    """Plus probability for every operation and blade under one assignment of seam sectors."""
    flat = ops.reshape(-1, 5, 5)
    diagonal = np.einsum("njj->nj", flat)
    weights = np.zeros(flat.shape, complex)
    for t in set(int(sectors[j, j]) for j in range(5)):
        trace = diagonal[:, [j for j in range(5) if sectors[j, j] == t]].sum(axis=1)
        weights += np.conj(trace)[:, None, None] * (sectors == t)[None]
    law = 0.5 + np.einsum("nik,bik,nki->nb", weights, blades, flat).imag / 25
    return law.reshape(ops.shape[:-2] + (len(blades),))


def one_owner():
    ops, blades, names = operations()
    packed = (LAW / "coupled/tables.bin.gz").read_bytes()
    raw = gzip.decompress(packed)
    assert sha(raw) == TABLE_HASH, "calibration table differs from the release"
    production = np.frombuffer(raw, "<f8", count=PROBABILITIES, offset=NUMERIC_OFFSET).reshape(120, 157, 24, 2).copy()
    production[:, :, 22:, :] = 0.5  # coupled_run.cpp: blades 22 and 23 read plus with probability one half
    production = production[:, 1:25].transpose(0, 1, 3, 2)  # chart, signed single-port pulse, return arm, blade

    registered = plus(ops, blades, sector_ids(Q, [0] * 5, [0] * 5))
    laws, rows = {}, {}
    for name, d in declarations(Q).items():
        laws[name] = plus(ops, blades, sector_ids(Q, d["off"], d["on"]))
        gap = np.abs(laws[name] - registered)
        rows[name] = {
            "reading_of_the_held_reference_by_level_thirds": d["reference"],
            "opening_flux_of_the_home_off_the_booked_seam_by_level_thirds": d["off"],
            "opening_flux_of_the_home_on_the_booked_seam_by_level_thirds": d["on"],
            "opening_balanced_at_the_home_by_level": [d["off"][i] + d["on"][i] == Q[i] + d["reference"][i] for i in range(5)],
            "opening_equal_for_all_five_levels": len(set(zip(d["off"], d["on"], strict=True))) == 1,
            "home_cut_before_booking_by_level_thirds": [d["off"][i] + d["on"][i] for i in range(5)],
            "settings_that_differ_from_the_registered_law_charts_30_31": [int((gap[[30, 31]] > 1e-9).sum()), int(gap[[30, 31]].size)],
            "settings_that_differ_from_the_registered_law_all_120_charts": [int((gap > 1e-9).sum()), int(gap.size)],
            "largest_difference": float(gap.max()),
        }
    b = names.index("22-33")
    uncharged = "uncharged_reference_balanced_flux_off_the_booked_seam"

    # the equality of the conjugate declaration with the one-opening law for any table of level charges
    rng = np.random.default_rng(7)
    tables = level_dependent = conjugate_equal = uncharged_differs = 0
    for _ in range(60):
        q = [int(x) for x in rng.integers(-4, 5, 5)]
        d = declarations(q)
        one_opening = plus(ops, blades, sector_ids(q, [0] * 5, [0] * 5))
        conjugate = plus(ops, blades, sector_ids(q, d["conjugate_reference"]["off"], d["conjugate_reference"]["on"]))
        balanced_uncharged = plus(ops, blades, sector_ids(q, d[uncharged]["off"], d[uncharged]["on"]))
        tables += 1
        level_dependent += len(set(q)) > 1
        conjugate_equal += bool(np.max(np.abs(conjugate - one_opening)) < 1e-12)
        uncharged_differs += bool(np.max(np.abs(balanced_uncharged - one_opening)) > 1e-9)
    return {
        "settings": {"charts": 120, "signed_single_port_pulses": 24, "return_arms": 2, "blades": 24,
                     "total": int(registered.size)},
        "code_level_charges_thirds": list(Q), "levels": "0, 1, 2 colour; 3 upper weak; 4 lower weak",
        "law_from_the_reader_text_largest_difference_from_the_production_table": float(np.max(np.abs(registered - production))),
        "declarations": rows,
        "largest_difference_on_charts_30_31": {
            "chart": 30, "arm": "corrected", "port": 4, "sign": "+", "blade": names[b],
            "registered": float(registered[30, 8, 1, b]), "uncharged_reference_balanced": float(laws[uncharged][30, 8, 1, b])},
        "random_integer_charge_tables": {
            "tables": tables, "tables_with_a_level_dependent_charge": level_dependent,
            "conjugate_reference_equals_the_one_opening_law_on_all_settings": conjugate_equal,
            "uncharged_balanced_reference_differs_on_some_setting": uncharged_differs},
    }, {"coupled/tables.bin.gz": sha(packed), "tables.bin (decompressed)": sha(raw),
        "coupled/gauge/atomic-rechart.json": sha((LAW / "coupled/gauge/atomic-rechart.json").read_bytes()),
        "coupled/ELECTRIC_READERS.md": sha((LAW / "coupled/ELECTRIC_READERS.md").read_bytes()),
        "model/experiments/joined_seam/current_epoch.py": sha((ROOT / "model/experiments/joined_seam/current_epoch.py").read_bytes())}


# ---------------------------------------------------------------- part B: field-free, raw archive arrays
def sphere(archive):
    manifest = (archive / f"level{LEVEL}/manifest.json").read_bytes()
    listed = json.loads(manifest)["files"]
    arrays, digests = {}, {f"observations/level{LEVEL}/manifest.json": sha(manifest)}
    for name, dtype, shape in (("rows.u8", np.uint8, (320, 48)), ("electric.i8", np.int8, (320, 8)),
                               ("neighbors.u32", "<u4", (320, 3))):
        data = (archive / f"level{LEVEL}/material" / name).read_bytes()
        assert sha(data) == listed[f"level{LEVEL}/material/{name}"]["sha256"], f"{name} differs from the run manifest"
        arrays[name] = np.frombuffer(data, dtype).reshape(shape).astype(np.int64)
        digests[f"level{LEVEL}/material/{name}"] = sha(data)
    rows, electric, neighbours = arrays["rows.u8"], arrays["electric.i8"], arrays["neighbors.u32"]
    n = len(rows)
    adjacent, strict = [set() for _ in range(n)], []
    for a in range(n):
        for slot in range(3):
            status, b = int(rows[a, 4 + slot]) >> 4, int(neighbours[a, slot])
            if status != 3:
                adjacent[a].add(b)
                adjacent[b].add(a)
                if status == 1 and a < b:
                    strict.append((a, b))
    component, components = [-1] * n, []
    for v in range(n):
        if component[v] >= 0:
            continue
        members, queue = [v], deque([v])
        component[v] = len(components)
        while queue:
            x = queue.popleft()
            for y in adjacent[x]:
                if component[y] < 0:
                    component[y] = len(components)
                    members.append(y)
                    queue.append(y)
        components.append(sorted(members))
    load = rows[:, 0]
    homes = [v for v in range(n) if load[v] == 1]
    prepared, settled = electric[:, 5], electric[:, 6]
    assert all(prepared[v] == settled[v] for v in homes), "a load-one home changed its stock under primary repair"
    bookings = [(a, int(neighbours[a, rows[a, 23]])) for a in range(n) if rows[a, 22] == 1]

    def declared(data_half, arm, placement, constants=None):
        """Reading of every held reference and the compensating charge of each component, in e/3."""
        reference = np.array([-data_half[v] if arm == "C" and load[v] == 1 else 0 for v in range(n)], dtype=np.int64)
        for v, c in (constants or {}).items():
            reference[v] += c
        compensating = np.zeros(n, dtype=np.int64)
        for members in components:
            total = int(sum(data_half[v] + reference[v] for v in members))
            if len(members) > 1 and total:
                compensating[members[0] if placement == "smallest" else members[-1]] = -total
        return reference, compensating

    def balls(seed, members):
        ball, frontier = set(seed), list(seed)
        layers = [set(ball)]
        while len(ball) < len(members):
            frontier = list(dict.fromkeys(y for x in frontier for y in adjacent[x] if y not in ball))
            if not frontier:
                break
            ball.update(frontier)
            layers.append(set(ball))
        return layers

    out = {"owners": n, "load_one_homes": len(homes), "strict_births": len(strict), "native_bookings": len(bookings),
           "components_of_enrolled_gateways": [len(members) for members in components],
           "data_half_readings_at_load_one_homes_thirds":
               {str(k): c for k, c in sorted(Counter(int(prepared[v]) for v in homes).items())},
           "planted_owners_preparation_load_and_data_half_reading_thirds":
               {str(v): [int(load[v]), int(prepared[v])] for v in PLANTED}}
    for arm in ("U", "C"):
        for placement in ("smallest", "largest"):
            reference, compensating = declared(prepared, arm, placement)
            enclosed = settled + reference + compensating  # Gauss: the facing owners' sum is the enclosed declared charge
            nested = nonzero = 0
            for a, b in strict:
                for ball in balls((a, b), components[component[a]]):
                    if not any(y not in ball for x in ball for y in adjacent[x]):
                        continue
                    nested += 1
                    nonzero += int(sum(enclosed[v] for v in ball)) % 3 != 0
            mixed = pattern = 0
            for a, b in bookings:
                if {int(settled[a]), int(settled[b])} != {0, 1}:
                    continue
                mixed += 1
                colour, neutral = (a, b) if settled[a] == 1 else (b, a)
                before = (int(enclosed[colour]) % 3, int(enclosed[neutral]) % 3)
                during = ((int(enclosed[colour]) - 1) % 3, (int(enclosed[neutral]) + 1) % 3)
                pattern += (before, during) == (((0, 0), (2, 1)) if arm == "C" else ((1, 0), (0, 1)))
            out[f"{arm}_{placement}"] = {
                "compensating_charges_thirds": {str(v): int(x) for v, x in enumerate(compensating) if x},
                "load_one_homes_with_fractional_cut_before_any_booking":
                    sum(1 for v in homes if int(prepared[v] + reference[v] + compensating[v]) % 3),
                "nested_cuts_around_strict_births": nested, "nested_cuts_with_nonzero_class": nonzero,
                "native_bookings_of_a_colour_stock_with_a_neutral_stock": mixed,
                "of_these_with_the_class_pattern_of_the_arm": pattern}

    def read(data_half, arm, constants=None):
        reference, compensating = declared(data_half, arm, "smallest", constants)
        cut = data_half + reference + compensating
        return {"load_one_homes_with_fractional_cut": int(sum(1 for v in homes if cut[v] % 3)),
                "first_such_homes": [v for v in homes if cut[v] % 3][:10],
                "compensating_charges_thirds": {str(v): int(x) for v, x in enumerate(compensating) if x},
                "compensating_charges_all_whole_units": bool(all(x % 3 == 0 for x in compensating)),
                "sum_of_the_constants_thirds": int(sum((constants or {}).values()))}

    shuffled, all_colour = prepared.copy(), prepared.copy()
    shuffled[homes] = np.random.default_rng(3).permutation(prepared[homes])
    all_colour[homes] = 1
    out["weakened_readers_and_constants"] = {
        "registered_data_half_readings": {arm: read(prepared, arm) for arm in ("U", "C")},
        "data_half_readings_shuffled_among_the_homes": {arm: read(shuffled, arm) for arm in ("U", "C")},
        "every_data_half_reading_set_to_plus_one_third": {arm: read(all_colour, arm) for arm in ("U", "C")},
        "arm_C_with_reference_constants_plus_one_third_and_minus_one_third_at_the_planted_owners":
            read(prepared, "C", {PLANTED[0]: 1, PLANTED[1]: -1}),
        "arm_C_with_reference_constant_plus_one_third_at_three_homes":
            read(prepared, "C", {homes[0]: 1, homes[1]: 1, homes[2]: 1}),
        "arm_C_with_one_common_reference_constant_plus_one_third_at_every_load_one_home":
            read(prepared, "C", {v: 1 for v in homes}),
    }
    return out, digests


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--archive", type=Path, required=True)
    args = cli.parse_args()
    owner, owner_inputs = one_owner()
    cuts, sphere_inputs = sphere(args.archive)
    report = {"release": RELEASE, "seed": SEED, "level": LEVEL, "electric_shot": 0,
              "inputs_sha256": {**owner_inputs, **sphere_inputs},
              "one_owner": owner, "level_2_sphere_without_a_field": cuts}
    OUT.write_text(compact(report))
    print("law from the reader text against the production table:",
          owner["law_from_the_reader_text_largest_difference_from_the_production_table"])
    for name, row in owner["declarations"].items():
        print(name, row["settings_that_differ_from_the_registered_law_charts_30_31"],
              row["settings_that_differ_from_the_registered_law_all_120_charts"], row["largest_difference"])
    print("largest difference:", owner["largest_difference_on_charts_30_31"])
    print("random charge tables:", owner["random_integer_charge_tables"])
    for key, row in cuts.items():
        print(key, json.dumps(row))


if __name__ == "__main__":
    main()

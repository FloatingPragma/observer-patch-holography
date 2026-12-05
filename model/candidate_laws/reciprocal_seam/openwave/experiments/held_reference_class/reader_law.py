"""The registered held-reference reader on one owner under four declarations of the opening field (exact).

Run from the RER root:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B \
        model/candidate_laws/reciprocal_seam/openwave/experiments/held_reference_class/reader_law.py

One home H with three gateways: the booked gateway to the receiver N and two more to the facing owners F1, F2.
H holds a five-level stock and its held reference in the Choi state sum_i |i>|i>/sqrt(5). A balanced opening field
(D E = rho on every term) is declared before any read, in the arms
    C   the reference of level i reads -q_i (conjugate generator): the home reads 0 on every term;
    Ua  the reference reads 0, and the flux q_i of the home leaves through a gateway other than the booked one;
    Ub  the reference reads 0, and that flux leaves through the booked gateway;
    Uc  the reference reads 0, and that flux leaves in equal thirds through the three gateways.
The declared opening is taken as the field on which the booked comparison runs: one preparation for the flux cohort
and the held-reference cohort, a declaration of this test.
The booked round trip of the release (two full exchanges through `electric.swap_term`, the receiver's operation U in
between) is applied term by term on the registered `electric.ElectricField`. The final readings of the three seams tag
each term. Terms with different tags do not interfere in the matter-only reader. The plus probability of the registered
effect (I + (|iB><I| + |I><iB|)/5)/2 on the returned stock and the reference is computed exactly in Q(exp(2 pi i/60))
with the registered charts, pulses and blades (`coupled/joint_structure.py`) and compared with the registered law
`joint_structure.held_plus` and with the calibration table `coupled/tables.bin.gz`.

Arm C carries the tags of the registered derivation, one seam state for all five levels, so its equality with
`held_plus` holds by construction and checks this reader. The deciding comparison is that of the uncharged arms
with the registered law. Writes reader-law.json beside this file.
"""
import gzip
import hashlib
import json
import os
import re
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

from model.candidate_laws.reciprocal_seam.coupled import joint_structure as js  # noqa: E402
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, swap_term  # noqa: E402
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import TABLE_HASH  # noqa: E402
from model.experiments.joined_seam.current_epoch import probe_blades  # noqa: E402

HERE = Path(__file__).resolve().parent
LAW = ROOT / "model/candidate_laws/reciprocal_seam"
OUT = HERE / "reader-law.json"
RELEASE = "20261203-electric-seams-v1"
CHARTS = (30, 31)  # the two charts with the most bookings on Level 2 (34 and 10 of 55) and in the registered receipt
Q = CHARGE_THIRDS[1:6]  # charges of the five code levels in e/3: (1, 1, 1, 0, -3)
H, N, F1, F2 = 0, 1, 2, 3
SEAMS = ((H, N), (H, F1), (H, F2))
FIELD, HALF, I = js.FIELD, js.HALF, js.I
ROOT3 = js.Z**5 + js.Z**-5  # 2 cos(pi/6)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def compact(obj):
    """Indented JSON with every list of numbers or short strings on one line."""
    text = json.dumps(obj, indent=1)
    return re.sub(r"\[\s+([-\w.,\s\"/]+?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text) + "\n"


def label(blocks):
    """A partition of the five levels as text: 012|3|4 groups the colour levels and keeps each weak level apart."""
    return "|".join("".join(str(level) for level in block) for block in blocks)


def value(x):
    """Complex value of an element of Q(z), z = exp(2 pi i/60)."""
    return sum(float(v) * complex(np.exp(2j * np.pi * j / 60)) for j, v in enumerate(reversed(x.to_list())))


def opening(arm, i):
    """Opening flux on the three seams of H for the term in which the stock is at level i (outward from H)."""
    q = Fraction(Q[i])
    if arm == "C":
        return {}, 0
    if arm == "Ua":
        return {(H, F1): q}, Q[i]
    if arm == "Ub":
        return {(H, N): q}, Q[i]
    if arm == "Uc":
        return {seam: q / 3 for seam in SEAMS}, Q[i]
    raise ValueError(arm)


def tags(arm, receiver_stock=4):
    """Final seam readings for the term (i -> k), through the registered field and booked exchange."""
    table, transit, before = [[None] * 5 for _ in range(5)], [None] * 5, [None] * 5
    for i in range(5):
        for k in range(5):
            start, home_charge = opening(arm, i)
            field = ElectricField(SEAMS, start)
            assert field.enclosed({H}) == home_charge, "opening field is not balanced at the home"
            before[i] = field.enclosed({H})
            field.apply_term(H, N, swap_term(i + 1, receiver_stock, field.read(H, N)))  # the stock leaves
            transit[i] = field.enclosed({H})
            field.apply_term(H, N, swap_term(receiver_stock, k + 1, field.read(H, N)))  # the stock returns at level k
            table[i][k] = tuple(field.read(*seam) for seam in SEAMS)
            assert field.enclosed({H}) - before[i] == Q[k] - Q[i]
    return table, before, transit


def partition_tags(blocks):
    """Tag of a balanced opening that tells the levels of different blocks apart, booked seam as registered."""
    block = {level: n for n, members in enumerate(blocks) for level in members}
    return [[(block[i], Q[k] - Q[i]) for k in range(5)] for i in range(5)]


def set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for smaller in set_partitions(rest):
        for n, block in enumerate(smaller):
            yield smaller[:n] + [[first] + block] + smaller[n + 1:]
        yield [[first]] + smaller


class Setting:
    """One receiver operation U with the products that every tagged law needs."""

    def __init__(self, operator, adjoint, blades):
        u, ua = operator.to_list(), adjoint.to_list()
        self.diag = [u[j][j] for j in range(5)]
        self.diag_conj = [ua[j][j] for j in range(5)]
        self.terms = []  # per blade: {(i, k): (B_ik U_ki, conj of it)}
        for blade in blades:
            b = blade.to_list()
            entry = {}
            for i in range(5):
                for k in range(5):
                    if b[i][k] != FIELD.zero:
                        entry[i, k] = (b[i][k] * u[k][i], b[k][i] * ua[i][k])
            self.terms.append(entry)

    def plus(self, tag):
        classes = {}
        for j in range(5):
            classes.setdefault(tag[j][j], []).append(j)
        out = []
        for entry in self.terms:
            total = FIELD.zero
            for label, members in classes.items():
                trace = sum((self.diag[j] for j in members), FIELD.zero)
                conj = sum((self.diag_conj[j] for j in members), FIELD.zero)
                pairs = [v for (i, k), v in entry.items() if tag[i][k] == label]
                if not pairs:
                    continue
                total += conj * sum((p for p, _ in pairs), FIELD.zero) - trace * sum((c for _, c in pairs), FIELD.zero)
            out.append(HALF + total / (50 * I))
        return out


def main():
    table_raw = gzip.decompress((LAW / "coupled/tables.bin.gz").read_bytes())
    assert hashlib.sha256(table_raw).hexdigest() == TABLE_HASH, "calibration table differs from the release"
    archived = js.table_probabilities(table_raw)
    entries = json.loads((LAW / "coupled/gauge/atomic-rechart.json").read_text())["port_maps_and_native_word_witnesses"]
    generators, opposite = js.turns()
    names = [name for name, _ in probe_blades()]
    blades = [js.constant_matrix(blade) for _, blade in probe_blades()]
    signs = [js.pulse(g, e) for g in generators for e in (5, -5)]

    arms = {}
    arm_records = {}
    for arm in ("C", "Ua", "Ub", "Uc"):
        tag, before, transit = tags(arm)
        for other in (0, 1, 5):  # the tag does not depend on the stock that the receiver lends
            assert tags(arm, other)[0] == tag
        arms[arm] = tag
        joint_before, joint_away = {}, {}
        for level_index in range(5):
            weight = Fraction(sum(1 for byte in range(255) if byte % 5 == level_index), 255)  # single_charge
            for joint, cut in ((joint_before, before), (joint_away, transit)):
                key = f"data half {Q[level_index]:+d}, home cut {int(cut[level_index]):+d}"
                joint[key] = joint.get(key, Fraction(0)) + weight
        arm_records[arm] = {
            "joint_law_of_data_half_reading_and_home_cut_before_booking_thirds": {k: str(v) for k, v in joint_before.items()},
            "joint_law_of_data_half_reading_and_home_cut_while_the_stock_is_away_thirds": {k: str(v) for k, v in joint_away.items()},
            "home_cut_before_booking_by_level_thirds": [str(x) for x in before],
            "home_cut_while_the_stock_is_away_neutral_receiver_stock_thirds": [str(x) for x in transit],
            "distinct_final_field_tags": len({t for row in tag for t in row}),
            "levels_grouped_by_opening_field": sorted(map(sorted, {
                tuple(j for j in range(5) if opening(arm, j)[0] == opening(arm, i)[0]) for i in range(5)})),
        }
    registered_tag = [[Q[k] - Q[i] for k in range(5)] for i in range(5)]
    assert all(arms["C"][i][k][0] == registered_tag[i][k] and arms["C"][i][k][1:] == (0, 0)
               for i in range(5) for k in range(5)), "arm C is not the registered flux-tag rule"

    partitions = [sorted(map(sorted, p)) for p in set_partitions(list(range(5)))]
    assert len(partitions) == 52
    part_tags = [partition_tags(p) for p in partitions]

    settings = []  # (chart, arm, pulse index, Setting, registered exact, registered untraced)
    for c in CHARTS:
        chart, inverse, _ = js.chart_pair(c, entries, generators, opposite)
        for arm in range(2):
            for t, turn in enumerate(signs):
                raw, raw_adjoint = turn * chart, inverse * signs[t ^ 1]
                pair = (inverse * raw, raw_adjoint * chart) if arm else (raw, raw_adjoint)
                settings.append((c, arm, t, Setting(*pair, blades), js.held_plus(*pair, blades),
                                 js.held_plus(*pair, blades, trace_flux=False)))

    # 1. arm C equals the registered law exactly and the production table numerically
    c_equal = c_total = 0
    table_error = 0.0
    laws = {arm: [] for arm in arms}
    for c, arm, t, setting, registered, _ in settings:
        for name, tag in arms.items():
            laws[name].append(setting.plus(tag))
        mine = laws["C"][-1]
        c_total += len(mine)
        c_equal += sum(a == b for a, b in zip(mine, registered, strict=True))
        expected = archived[c, 1 + t, :, arm].copy()
        expected[22:] = 0.5  # production kernel: blades 22 and 23 read plus with probability one half
        table_error = max(table_error, float(np.max(np.abs(np.array([value(x).real for x in mine]) - expected))))

    # 2. each uncharged pattern against the registered law
    def compare(law):
        differing, largest, where, by_blade = 0, 0.0, None, [0] * 24
        for (c, arm, t, _, registered, _), mine in zip(settings, law, strict=True):
            for b, (x, y) in enumerate(zip(mine, registered, strict=True)):
                if x != y:
                    differing += 1
                    by_blade[b] += 1
                    d = abs(value(x - y).real)
                    if d > largest:
                        largest, where = d, {"chart": c, "arm": ["raw", "corrected"][arm], "port": t // 2,
                                             "sign": "+-"[t % 2], "blade": names[b],
                                             "registered": value(y).real, "this_arm": value(x).real}
        return {"settings": len(settings) * 24, "settings_that_differ_from_the_registered_law": differing,
                "largest_difference": largest, "largest_difference_at": where,
                "differing_settings_by_blade_in_the_order_of_blades": by_blade}

    comparison = {arm: compare(laws[arm]) for arm in arms}

    # 3. exact scale of the signed contrast on colour blades, corrected arm: registered (3 + sqrt 3), uncharged 3
    colour_blades = [0, 1, 4, 5, 6, 7, 12, 13]
    index = {(c, arm, t): n for n, (c, arm, t, *_r) in enumerate(settings)}
    scale_checked = scale_holds = nonzero = 0
    example = None
    for c in CHARTS:
        for port in range(12):
            plus, minus = index[c, 1, 2 * port], index[c, 1, 2 * port + 1]
            for b in colour_blades:
                contrast_c = laws["C"][plus][b] - laws["C"][minus][b]
                contrast_u = laws["Ua"][plus][b] - laws["Ua"][minus][b]
                scale_checked += 1
                scale_holds += contrast_u * (3 + ROOT3) == 3 * contrast_c
                nonzero += contrast_c != FIELD.zero
                if example is None and b == 0 and contrast_c != FIELD.zero:
                    example = {"chart": c, "port": port, "blade": names[b], "arm": "corrected",
                               "signed_contrast_registered": value(contrast_c).real,
                               "signed_contrast_uncharged": value(contrast_u).real}
    pure_total = scale_checked

    # 4. all 52 ways a balanced opening can tell the five levels apart
    scan = []
    for blocks, tag in zip(partitions, part_tags, strict=True):
        differing = 0
        for (_, _, _, setting, registered, _) in settings:
            differing += sum(a != b for a, b in zip(setting.plus(tag), registered, strict=True))
        scan.append({"blocks": blocks, "settings_that_differ": differing})
    matching = [row["blocks"] for row in scan if row["settings_that_differ"] == 0]
    uncharged_blocks = [[0, 1, 2], [3], [4]]
    assert sorted(map(sorted, uncharged_blocks)) in partitions

    # 5. reader control: without any seam record the weak X and Y blades leave one half
    untraced = sum(1 for (*_s, registered, free) in settings for b in (22, 23) if free[b] != HALF)
    traced_half = sum(1 for (*_s, registered, free) in settings for b in (22, 23) if registered[b] == HALF)

    report = {
        "release": RELEASE, "seed": None,
        "note": "one-owner calculation on the registered instrument; no sphere and no seed enters",
        "supplied_by_construction": "arm C carries the seam tags of the registered derivation (asserted before any law "
                                    "is computed), so its equality with held_plus checks this reader and is no "
                                    "finding about the release",
        "inputs_sha256": {
            "coupled/tables.bin.gz": sha(LAW / "coupled/tables.bin.gz"),
            "tables.bin (decompressed)": TABLE_HASH,
            "coupled/gauge/atomic-rechart.json": sha(LAW / "coupled/gauge/atomic-rechart.json"),
            "coupled/joint_structure.py": sha(LAW / "coupled/joint_structure.py"),
            "electric.py": sha(LAW / "electric.py"),
            "model/experiments/joined_seam/current_epoch.py": sha(ROOT / "model/experiments/joined_seam/current_epoch.py"),
        },
        "code_level_charges_thirds": list(Q), "levels": "0, 1, 2 colour; 3 upper weak; 4 lower weak",
        "charts": list(CHARTS), "signed_single_port_pulses": 24, "blades": names, "return_arms": ["raw", "corrected"],
        "arms": arm_records,
        "arm_C_equals_registered_held_plus_exactly": [c_equal, c_total],
        "arm_C_largest_difference_from_production_table": table_error,
        "arms_against_registered_law": comparison,
        "corrected_arm_colour_block_blades_contrast_uncharged_times_3_plus_sqrt3_equals_3_times_registered":
            [scale_holds, pure_total],
        "corrected_arm_colour_blade_contrasts_nonzero_registered": nonzero,
        "contrast_example": example,
        "partition_scan": {"partitions": len(scan),
                           "partitions_equal_to_registered_law_on_all_settings": [label(b) for b in matching],
                           "uncharged_arm_blocks": label(uncharged_blocks),
                           "smallest_number_of_differing_settings_among_the_other_51":
                               min(r["settings_that_differ"] for r in scan if r["blocks"] not in matching),
                           "settings_that_differ_by_partition":
                               {label(r["blocks"]): r["settings_that_differ"] for r in scan}},
        "reader_control_weak_xy_blades": {
            "settings": len(settings) * 2,
            "registered_law_reads_one_half": traced_half,
            "same_reader_with_no_seam_record_differs_from_one_half": untraced},
    }
    OUT.write_text(compact(report))
    print("arm C equals registered law:", c_equal, "of", c_total, "; table error", table_error)
    for arm, row in comparison.items():
        print(arm, row["settings_that_differ_from_the_registered_law"], "of", row["settings"], "differ; largest",
              row["largest_difference"])
    print("colour block contrast scale 3/(3+sqrt3):", scale_holds, "of", pure_total, "; nonzero", nonzero)
    print("partitions equal to registered law:", [label(b) for b in matching], "of", len(scan))
    print("weak XY control: registered 1/2 on", traced_half, "; no seam record differs on", untraced, "of",
          len(settings) * 2)


if __name__ == "__main__":
    main()

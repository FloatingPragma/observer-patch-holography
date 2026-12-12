"""OpenWave row 8 on Reciprocal Seam: offline recomputation of the headline numbers.

Run from the repository root:

    python3 -I -B openwave/8/headline.py

Standard library only. The script reads the receipts copied into data/ and imports
nothing from the research code. It recomputes each headline from the rawest entries
the receipts hold, compares it with the value the package states, prints it, and exits
nonzero on any mismatch. It also runs negative controls: changed inputs that must be
rejected. Values that only exist as stored summaries are labelled "read back".
"""

import cmath
import gzip
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

# Values stated in PR.md, CELL.md, METHOD_NOTE.md and README.md of this package.
STATED = {
    "restore_probability": F(1, 2),
    "material_meter_input": F(65, 2),
    "material_meter_output": F(1),
    "material_meter_decrease": F(63, 2),
    "pair_excess_over_two_singles": F(16),
    "gram": [[6, -1, 0], [-1, 6, -1], [0, -1, 6]],
    "effective_resistance": F(169, 204),
    "wave_energy": F(35, 408),
    "far_determinant": F(-68, 3486784401),
    "first_far_tick": 3,
    "first_far_difference": F(1, 729),
    "wave_by_circulation": {-1: F(0), 0: F(35, 408), 1: F(35, 102)},
    "certified_interval_6dp": ("0.0856404", "0.0859244"),
    "census": {"level1": (3, 0, 3), "level2": (20, 12, 8), "level3": (61, 33, 28),
               "level4": (218, 116, 102), "level202-r7904": (37, 20, 17)},
    "spheres_restored": (161, 302),
    "camera_remote_response": 17,
    "camera_resolved_by_tick_64": 14,
    "joint_probability_outer_74T": "0.499985433",
    "missed_contact_outer_74T": "0.000029135",
    "middle_half_period_cleared": F(2, 297),
    "balanced_even_exposure_4": (72031, 81531),
    "balanced_left_two_odd_exposure_16": (7731, 82234),
}


def load(name):
    with open(DATA / name, "rb") as handle:
        raw = handle.read()
    if name.endswith(".gz"):
        raw = gzip.decompress(raw)
    return json.loads(raw)


def require(condition, message):
    if not condition:
        raise ValueError(message)


# ---------------------------------------------------------------- exact linear algebra
def mat(rows):
    return [[F(x) for x in row] for row in rows]


def mul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]


def transpose(a):
    return [list(col) for col in zip(*a)]


def eye(n):
    return [[F(int(i == j)) for j in range(n)] for i in range(n)]


def block(a, b, c, d):
    return [ra + rb for ra, rb in zip(a, b)] + [rc + rd for rc, rd in zip(c, d)]


def scale(s, a):
    return [[s * x for x in row] for row in a]


def add(a, b):
    return [[x + y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def det_inv(a):
    """Determinant and inverse by Gauss-Jordan elimination in exact arithmetic."""
    n = len(a)
    m = [row[:] + e for row, e in zip(a, eye(n))]
    det = F(1)
    for col in range(n):
        pivot = next((r for r in range(col, n) if m[r][col] != 0), None)
        require(pivot is not None, "Singular matrix")
        if pivot != col:
            m[col], m[pivot] = m[pivot], m[col]
            det = -det
        p = m[col][col]
        det *= p
        m[col] = [x / p for x in m[col]]
        for r in range(n):
            if r != col and m[r][col] != 0:
                f = m[r][col]
                m[r] = [x - f * y for x, y in zip(m[r], m[col])]
    return det, [row[n:] for row in m]


def vec_dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def matvec(a, v):
    return [vec_dot(row, v) for row in a]


# ---------------------------------------------------------------- 1. native channel
WEAK = {0: (0, 0), 4: (1, 0), 5: (1, -3), 6: (2, -3)}  # stock code: (load, charge in thirds)


def native_channel(nc):
    out = {}
    arms = nc["arms"]
    for name, arm in arms.items():
        excess = [WEAK[s][1] - WEAK[r][1] for s, r in zip(arm["input"], arm["reference"])]
        require(excess == arm["input_excess_thirds"], f"Charge excess of arm {name} differs")
        total = sum(F(h["probability"]) for h in arm["histories"])
        require(total == 1, f"Outcome probabilities of arm {name} do not sum to one")
        for h in arm["histories"]:
            require(F(h["amplitude"]) ** 2 == F(h["probability"]), f"Born weight of arm {name} differs")
            rel = [WEAK[s][1] - WEAK[r][1] for s, r in zip(h["output"], arm["reference"])]
            require(rel == h["relative_charge_thirds"], f"Output charge of arm {name} differs")
        restored = sum(F(h["probability"]) for h in arm["histories"] if h["output"] == arm["reference"])
        require(restored == F(arm["restored_reference_probability"]), f"Restoration of arm {name} differs")
        # Material meter H = 8 (n_L - n_R)^2 + (I - S)/2 on a sharp input word.
        nl, nr = WEAK[arm["input"][0]][0], WEAK[arm["input"][1]][0]
        mean_in = 8 * (nl - nr) ** 2 + F(arm["input_meter"]["odd_probability"])
        require(mean_in == F(arm["input_meter"]["mean"]), f"Input meter of arm {name} differs")
        out[name] = restored
    pair = arms["pair"]
    require(out["pair"] == STATED["restore_probability"], "Pair restoration probability differs from 1/2")
    for name in ("reference", "negative_only", "positive_only", "pair_abstention"):
        require(out[name] in (0, 1) and (out[name] == 1) == (name == "reference"),
                f"Control arm {name} restores unexpectedly")
    # Conjugation J: complement both weak bits (0<->6, 4<->5), then reverse the endpoints.
    jmap = {0: 6, 6: 0, 4: 5, 5: 4}
    for s, (n, q) in WEAK.items():
        require(WEAK[jmap[s]] == (2 - n, -3 - q), "J does not send (n, q) to (2 - n, -3 - q)")
    conj = lambda word: [jmap[word[1]], jmap[word[0]]]
    require(conj(pair["input"]) == pair["input"] and conj(pair["reference"]) == pair["reference"],
            "J with endpoint reversal does not fix the pair and its reference")
    require(conj(arms["negative_only"]["input"]) == arms["positive_only"]["input"],
            "J does not exchange the two single switches")
    m_in = F(pair["input_meter"]["mean"])
    m_out = F(pair["output_meter_before_resolving_charges"]["mean"])
    require(m_out == 8 * 0 + 2 * F(pair["output_meter_before_resolving_charges"]["odd_probability"]) / 2,
            "Output meter mean is not the odd-exchange reading")
    require((m_in, m_out, m_in - m_out) == (STATED["material_meter_input"], STATED["material_meter_output"],
                                           STATED["material_meter_decrease"]), "Material meter differs")
    excess16 = m_in - 2 * F(arms["negative_only"]["input_meter"]["mean"]) + F(arms["reference"]["input_meter"]["mean"])
    require(excess16 == STATED["pair_excess_over_two_singles"] == F(nc["pair_input_energy_minus_two_singles_plus_reference"]),
            "Pair energy excess differs")
    exhaust = nc["all_sharp_references"]
    require(exhaust["sharp_input_reference_pairs"] == 49 ** 2 and len(exhaust["opposite_unit_sources_with_nonzero_restoration"]) == 2,
            "Read-back exhaustive classification differs")
    return {"restore_probability": out["pair"], "meter_in": m_in, "meter_out": m_out}


# ---------------------------------------------------------------- 2. radiative readout
H = F(1, 3)
PROBE = (1557806886, 1557806887)
QUANTUM = F(1, 2 ** 24)


def aperture(wiring):
    edges = [(e["a"], e["b"]) for e in wiring["edges"]]
    faces = wiring["faces"]
    c = [[F(0)] * len(faces) for _ in edges]
    for j, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1]):
            c[edges.index(tuple(sorted((a, b))))][j] = F(1 if a < b else -1)
    return edges, c


class FarMeter:
    def __init__(self, c, edge):
        g = mul(transpose(c), c)
        n = len(g)
        i = eye(n)
        self.transfer = block(add(i, scale(-H * H, g)), scale(H, i), scale(-H, g), i)
        self.metric = block(g, scale(-H / 2, g), scale(-H / 2, g), i)
        require(mul(mul(transpose(self.transfer), self.metric), self.transfer) == self.metric,
                "The free-packet energy is not conserved by the field step")
        read = [c[edge][:] + [F(0)] * n]
        rows, power = [], eye(2 * n)
        self.samples = 2 * n + 1
        for _ in range(self.samples):
            rows.append(mul(read, power)[0])
            power = mul(power, self.transfer)
        diff = [[F((k == r + 1) - (k == r)) for k in range(self.samples)] for r in range(self.samples - 1)]
        self.det, inv = det_inv(mul(diff, rows))
        self.decoder = mul(inv, diff)
        self.gram = g

    def energy(self, readings):
        coords = matvec(self.decoder, readings)
        return vec_dot(coords, matvec(self.metric, coords)) / 2

    def interval(self, readings):
        rounded = [QUANTUM * round(v / QUANTUM) for v in readings]
        coords = matvec(self.decoder, rounded)
        radii = [sum(abs(x) for x in row) * QUANTUM / 2 for row in self.decoder]
        centre = vec_dot(coords, matvec(self.metric, coords)) / 2
        mc = [abs(x) for x in matvec(self.metric, coords)]
        absm = [[abs(x) for x in row] for row in self.metric]
        error = vec_dot(radii, mc) + vec_dot(radii, matvec(absm, radii)) / 2
        return max(F(0), centre - error), centre + error


def radiative(rr, wiring):
    require(rr["wiring_sha256"] == "9ad23f0c879985a8aa91f055557dd4c89b409ddb6d7d7e64e92da3f6095367d0",
            "Radiative receipt names another wiring")
    edges, c = aperture(wiring)
    meter = FarMeter(c, edges.index(PROBE))
    require(meter.gram == mat(STATED["gram"]), "Face Gram matrix differs")
    # Source split: P = C G^-1 C^T, impulse -1 on the contact seam.
    _, ginv = det_inv(meter.gram)
    proj = mul(mul(c, ginv), transpose(c))
    j = edges.index(tuple(rr["source"]))
    impulse = [F(0)] * len(edges)
    impulse[j] = F(-1)
    wave = matvec(proj, impulse)
    longitudinal = [x - y for x, y in zip(impulse, wave)]
    resistance = vec_dot(longitudinal, longitudinal)
    require(vec_dot(wave, wave) == 1 - resistance, "Single-link split misses a sector")
    require(resistance == STATED["effective_resistance"] == F(rr["effective_resistance"]), "Effective resistance differs")
    require((1 - resistance) / 2 == STATED["wave_energy"], "Wave energy (1 - R)/2 differs")
    require(meter.det == STATED["far_determinant"] == F(rr["far_six_difference_determinant"]),
            "Six-difference determinant differs")
    energies = {}
    for trial in rr["trials"]:
        k = trial["incoming_cycle_multiple"]
        for key, outcome in trial["outcomes"].items():
            m = outcome["measurement"]
            flux = [F(x) for x in m["far_flux_e"]]
            e = meter.energy(flux)
            clear = int(key == "cleared")
            require(e == F(m["far_energy"]) == (k + clear) ** 2 * (1 - resistance) / 2,
                    f"Far calorimeter differs at k={k}, {key}")
            lo, hi = meter.interval(flux)
            require([lo, hi] == [F(x) for x in m["far_energy_from_24_bit_reads_interval"]],
                    f"24-bit interval differs at k={k}, {key}")
            require(lo <= e <= hi, "Finite-resolution interval misses the exact energy")
            require(sum(F(b["amplitude"]) ** 2 for b in outcome["branches"]) == F(1, 2),
                    f"Branch probability differs at k={k}, {key}")
            energies[(k, key)] = (e, lo, hi)
    for k, value in STATED["wave_by_circulation"].items():
        require(energies[(k, "cleared")][0] == value, f"Clearing-branch wave energy differs at k={k}")
    require(energies[(0, "retained")][0] == 0, "The nonclearing branch of the curl-free preparation is not dark")
    for name in ("held_strict_input", "ordinary_restored_reference"):
        require(meter.energy([F(x) for x in rr[name]["far_flux_e"]]) == 0, f"Static control {name} is not dark")
    held = [F(x) for x in rr["held_strict_input"]["far_flux_e"]]
    cleared = [F(x) for x in next(t for t in rr["trials"] if t["incoming_cycle_multiple"] == 0)
               ["outcomes"]["cleared"]["measurement"]["far_flux_e"]]
    contrast = [a - b for a, b in zip(cleared, held)]
    require(contrast == [F(x) for x in rr["clear_minus_held_far_flux_e"]], "Clear-minus-held series differs")
    first = next(n for n, v in enumerate(contrast) if v)
    require((first, contrast[first]) == (STATED["first_far_tick"], STATED["first_far_difference"]),
            "First far contrast differs")
    lo, hi = energies[(0, "cleared")][1:]
    shown = (f"{math.floor(lo * 10**7) / 10**7:.7f}", f"{math.ceil(hi * 10**7) / 10**7:.7f}")
    require(shown == STATED["certified_interval_6dp"], "Certified interval, rounded outward, differs")
    # Read back: absolute field energies depend on the supplied background gradient, absent from data/.
    k0 = next(t for t in rr["trials"] if t["incoming_cycle_multiple"] == 0)
    read_back = F(k0["outcomes"]["cleared"]["measurement"]["total_field_energy_after"]) - F(k0["initial_total_field_energy"])
    require(read_back == F(25, 102) == F(k0["outcomes"]["cleared"]["change_in_total_field_energy"]),
            "Read-back absolute field change differs")
    return {"meter": meter, "energies": energies, "resistance": resistance, "shown": shown,
            "contrast": contrast, "absolute_change_read_back": read_back}


# ---------------------------------------------------------------- 3. contact census
def census(readings, survey):
    counts = {}
    restored_level202 = set()
    for run, record in readings["runs"].items():
        restored = persist = 0
        for a, b in record["contacts"]:
            double, vacancy = (a, b) if a[4] == 2 else (b, a)
            require(double[4] == 2 and vacancy[4] == 0 and double[6] == -3 and vacancy[6] == 0,
                    f"{run}: a strict contact is not a double meeting a vacancy")
            require(double[5] == 1 and vacancy[5] == 1, f"{run}: the strict contact leaves no two singles")
            if (double[7], vacancy[7], double[8], vacancy[8]) == (0, -3, 3, -3):
                restored += 1
                if run == "level202-r7904":
                    restored_level202.add(tuple(sorted((a[0], b[0]))))
            elif (double[7], vacancy[7], double[8], vacancy[8]) == (-3, 0, 0, 0):
                persist += 1
            else:
                raise ValueError(f"{run}: an endpoint record is neither branch")
        counts[run] = (len(record["contacts"]), restored, persist)
        stored = survey["census"][run]
        require(counts[run] == (stored["strict_contacts"], stored["both_relative_charges_restored"],
                                stored["both_relative_charges_persist"]), f"{run}: stored census differs")
    require(counts == STATED["census"], "Census differs from the stated counts")
    spheres = [counts[f"level{n}"] for n in (1, 2, 3, 4)]
    total = (sum(x[1] for x in spheres), sum(x[0] for x in spheres))
    require(total == STATED["spheres_restored"], "Complete-sphere restoration total differs")
    contacts = survey["camera"]["contacts"]
    require({tuple(sorted(x["edge"])) for x in contacts if x["archived_left_outward_thirds"] != 0} == restored_level202,
            "Camera clearing set differs from the raw endpoint records")
    clearing = [x for x in contacts if x["archived_left_outward_thirds"] != 0]
    remote = sum(x["remote_faces_with_signal"] > 0 for x in clearing)
    resolved = 0
    for x in contacts:
        r = x["geometric_receiver"]
        if r is None:
            continue
        bins = r["signed_magnetic_bins"]
        require(len(bins) == survey["camera"]["receiver_last_tick"] + 1, "Receiver trace length differs")
        first = next((n for n, v in enumerate(bins) if v), None)
        require(first == r["first_resolved_tick"], "First resolved tick disagrees with the binned trace")
        if x in clearing and first is not None:
            resolved += 1
    require((remote, resolved) == (STATED["camera_remote_response"], STATED["camera_resolved_by_tick_64"]),
            "Camera receiver counts differ")
    return counts, total, remote, resolved


# ---------------------------------------------------------------- 4. incoming collision
def incoming(ic):
    two_h = ic["twice_material_generator"]
    require(two_h == [[17, -1, 0], [-1, 34, -1], [0, -1, 17]], "Lead generator differs")
    # Even sector in the basis s = (mouth + outer)/sqrt2, m = middle: 2H = [[17, -sqrt2], [-sqrt2, 34]].
    root = math.sqrt(297)
    lam = [(51 - root) / 4, (51 + root) / 4]  # eigenvalues of H

    def even_vectors():
        vs = []
        for value in lam:
            # (17/2 - value) x - (sqrt2/2) y = 0
            x, y = math.sqrt(2) / 2, 17 / 2 - value
            norm = math.hypot(x, y)
            vs.append((x / norm, y / norm))
        return vs

    vs = even_vectors()

    def evolve_even(t, start):
        return [sum(v[i] * v[j] * cmath.exp(-1j * value * t) for v, value in zip(vs, lam)) for i, j in
                [(0, start), (1, start)]]

    period = 4 * math.pi / root

    def outer_mouth(t):
        s_amp = evolve_even(t, 0)[0]
        return abs(0.5 * (s_amp - cmath.exp(-1j * 8.5 * t))) ** 2

    p74 = outer_mouth(74 * period)
    p37 = outer_mouth(37 * period)
    middle = 0.5 * abs(evolve_even(period / 2, 1)[0]) ** 2
    trials = {t["preparation"]: t for t in ic["trials"]}
    require(f"{p74 / 2:.9f}" == STATED["joint_probability_outer_74T"] ==
            f"{trials['outer_launch']['joint_probabilities']['cleared']:.9f}", "Outer 74T joint probability differs")
    require(f"{1 - p74:.9f}" == STATED["missed_contact_outer_74T"], "Outer 74T missed-contact probability differs")
    require(abs(p37 / 2 - trials["outer_half_exposure"]["joint_probabilities"]["cleared"]) < 5e-10,
            "Outer 37T joint probability differs")
    require(abs(middle / 2 - float(STATED["middle_half_period_cleared"])) < 1e-12 and
            F(ic["middle_gate_joint_probability_exact"]) == STATED["middle_half_period_cleared"],
            "Middle half-period probability differs")
    require(trials["withheld_contact"]["joint_probabilities"]["cleared"] == 0 and
            trials["closed_mouth_bond"]["joint_probabilities"]["cleared"] == 0 and
            trials["separated_zero_exposure"]["joint_probabilities"]["cleared"] == 0,
            "A control that cannot clear reports clearing")
    require(abs(trials["outer_launch"]["material_exposure"] - 74 * period) < 5e-8, "Appointment exposure differs")
    return {"outer74": p74 / 2, "missed": 1 - p74, "outer37": p37 / 2, "middle": middle / 2}


# ---------------------------------------------------------------- 5. balanced collision (seeded draws)
def balanced(bc):
    reads = {(r["gateway"], r["exposure"]): r for r in bc["reads"]}
    out = {}
    for key, r in reads.items():
        counts = r["counts_by_odd_pair_mask"]
        require(sum(counts) == r["accepted"], f"Mask counts of bank {key} do not sum to the accepted launches")
        require(r["issued"] == r["accepted"] + sum(r["rejections_reference_endpoints_first_odd_second_odd"]),
                f"Issued launches of bank {key} are not all accounted for")
        even = sum(c for mask, c in enumerate(counts) if not mask & 0b1001)
        left = counts[0b0011]
        out[key] = (even, left, r["accepted"])
    require(out[("open", 4)][0::2] == STATED["balanced_even_exposure_4"], "Exposure-4 even count differs")
    require((out[("open", 16)][1], out[("open", 16)][2]) == STATED["balanced_left_two_odd_exposure_16"],
            "Exposure-16 left coincidence count differs")
    require(out[("gateway_held", 4)][1] == 0 and out[("gateway_held", 16)][1] == 0,
            "Parked gateway shows a left coincidence")
    return out


# ---------------------------------------------------------------- negative controls
def negative_controls(rr, wiring, readings, survey, nc):
    rejected = []

    def expect_rejection(label, thunk):
        try:
            thunk()
        except ValueError as error:
            rejected.append((label, str(error)))
            return
        raise SystemExit(f"NEGATIVE CONTROL NOT REJECTED: {label}")

    changed = json.loads(json.dumps(rr))
    flux = changed["trials"][1]["outcomes"]["cleared"]["measurement"]["far_flux_e"]
    flux[4] = str(F(flux[4]) + F(1, 729))
    expect_rejection("one far-seam reading of the clearing branch raised by 1/729 e",
                     lambda: radiative(changed, wiring))
    swapped = json.loads(json.dumps(rr))
    t0 = swapped["trials"][1]["outcomes"]
    t0["cleared"]["measurement"]["far_flux_e"] = t0["retained"]["measurement"]["far_flux_e"]
    expect_rejection("dark nonclearing series offered as the clearing record", lambda: radiative(swapped, wiring))
    moved = json.loads(json.dumps(wiring))
    moved["faces"][2] = list(reversed(moved["faces"][2]))
    expect_rejection("far face orientation reversed in the wiring", lambda: radiative(rr, moved))
    flipped = json.loads(json.dumps(readings))
    a, b = flipped["runs"]["level202-r7904"]["contacts"][2]
    double, vacancy = (a, b) if a[4] == 2 else (b, a)
    double[7], vacancy[7], double[8], vacancy[8] = -3, 0, 0, 0
    expect_rejection("one Level 202 clearing contact rewritten as persisting", lambda: census(flipped, survey))
    charged = json.loads(json.dumps(nc))
    charged["arms"]["pair"]["reference"] = [5, 4]
    expect_rejection("pair compared with the swapped two-single reference", lambda: native_channel(charged))
    return rejected


def main():
    rr, wiring = load("radiative-readout.json"), load("collective-wiring.json")
    readings, survey = load("contact-readings.json.gz"), load("contact-survey.json")
    nc, ic, bc = load("native-channel.json"), load("incoming-collision.json"), load("balanced-collision.json")
    try:
        native = native_channel(nc)
        rad = radiative(rr, wiring)
        counts, total, remote, resolved = census(readings, survey)
        inc = incoming(ic)
        bal = balanced(bc)
    except ValueError as error:
        print(f"FAIL: {error}")
        return 1
    rejected = negative_controls(rr, wiring, readings, survey, nc)
    e = rad["energies"]
    print("OpenWave row 8, Reciprocal Seam: headline recomputation from data/")
    print(f"  strict contact, both reference charges restored: probability {native['restore_probability']} (exact columns)")
    print(f"  material meter on the contact: {native['meter_in']} -> {native['meter_out']} exchange units "
          f"(decrease {native['meter_in'] - native['meter_out']})")
    print(f"  aperture Gram matrix C^T C = {STATED['gram']}; effective resistance R = {rad['resistance']}")
    print(f"  wave energy (1 - R)/2 = {(1 - rad['resistance']) / 2}")
    print(f"  far meter determinant of six differences = {rad['meter'].det}")
    for k in (-1, 0, 1):
        print(f"  k={k:+d}: far energy cleared {e[(k, 'cleared')][0]}, nonclearing {e[(k, 'retained')][0]}")
    print(f"  first far contrast: tick {STATED['first_far_tick']}, {STATED['first_far_difference']} e")
    print(f"  24-bit certified interval (k=0, cleared): [{rad['shown'][0]}, {rad['shown'][1]}]")
    print(f"  read back: absolute field meter change on the k=0 clearing branch {rad['absolute_change_read_back']}")
    for run, (n, r, p) in counts.items():
        print(f"  census {run}: {n} strict contacts, {r} restored, {p} persist")
    print(f"  complete spheres: {total[0]} of {total[1]} restored")
    print(f"  Level 202 camera clearing contacts: {remote} with a remote response, {resolved} resolved by tick 64")
    print(f"  incoming lead, outer launch at 74T: joint probability {inc['outer74']:.9f}, "
          f"missed contact {inc['missed']:.9f}")
    print(f"  incoming lead, outer launch at 37T: {inc['outer37']:.9f}; middle launch at T/2: {inc['middle']:.9f} (= 2/297)")
    print(f"  balanced guide (seeded draws): exposure 4 both original pairs even {bal[('open', 4)][0]} of "
          f"{bal[('open', 4)][2]}; exposure 16 left two odd {bal[('open', 16)][1]} of {bal[('open', 16)][2]}; "
          f"parked {bal[('gateway_held', 4)][1]} and {bal[('gateway_held', 16)][1]}")
    for label, reason in rejected:
        print(f"  negative control rejected: {label} -> {reason}")
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())

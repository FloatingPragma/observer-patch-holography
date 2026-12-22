"""Acquire a local maintenance tape and independent terminal colour tag banks."""
import argparse
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import re

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_defect_catalogue.particle_search import colour_and_nucleons as colour

from . import sphere


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
SEED, SHOTS = 583021, 65_536
MODES = ("sphere product", "mixed product", "permutation mixture", "determinant",
         "broken determinant", "separated determinant")
N_PANELS = 2 * len(MODES) * 2  # two face occupations, two cuts per preparation
DIGITS = np.array(list(product(range(3), repeat=3)))
BASES = colour.AXES
SETTINGS = list(product(range(4), repeat=3))
EYE = np.eye(3)
DET = colour.determinant()


def tensor(matrices):
    a, b, c = matrices
    return np.kron(a, np.kron(b, c))


def initial(source):
    if source == "sphere product":
        return colour.density(np.eye(27)[0])
    if source == "mixed product":
        return np.eye(27) / 27
    ideal = colour.density(DET)
    if source == "permutation mixture":
        return np.diag(ideal.diagonal())
    if "determinant" in source:
        return ideal
    raise ValueError(f"unknown face preparation {source}")


def lose_first_port(rho):
    return np.kron(EYE / 3, np.trace(rho.reshape(3, 9, 3, 9), axis1=0, axis2=2))


def marginal(rho, site):
    ordered = np.moveaxis(rho.reshape((3,) * 6), (site, site + 3), (0, 3)).reshape(3, 9, 3, 9)
    return np.trace(ordered, axis1=1, axis2=3)


@cache
def turns(labels, active):
    generators = law.generators(*law.port_vectors())
    p, q = labels
    s = np.sqrt(2.) if active else 0.
    u = law.seam_unitary(law.seam_terms(generators[p], generators[q]), s)
    # Apply the actual local Kraus branch at each targeted sharp-sector port.
    family = law.kraus(u)
    return [k[3*b:3*b+3, 3*b:3*b+3] for b, k in enumerate(family)]


def live_log(steps, words, rng):
    """Each bank uses independent copies. With mixed marginals their spectra are stationary."""
    rows = []
    for left, right, _, _ in steps:
        a, b = (law.SECTORS[words[i]] / 3 for i in (left, right))
        overlaps = [law.probability(x, y) for x, y in ((a, a), (b, b), (a, b))]
        signs = [1 if rng.random() < (1 + overlap) / 2 else -1 for overlap in overlaps]
        rows.append(signs)
    return rows


def active(signs):
    a, b, ab = signs
    return a + b - 2 * ab > 0


def effort(steps, signs, ports, word):
    rows = []
    for i, ((a, b, labels, _), bank) in enumerate(zip(steps, signs, strict=True)):
        if a in ports or b in ports:
            identity = all(np.allclose(t, EYE, atol=1e-14, rtol=0) for t in turns(labels, True))
            rows.append((i, int(active(bank)), int(active(bank) and not identity),
                         int(word[a] != word[b])))
    result = []
    for lo, hi in ((0, 42), (42, 84)):
        window = [r for r in rows if lo <= r[0] < hi]
        total, unequal = len(window), sum(r[3] for r in window)
        expected = (total - unequal) * Fraction(8, 27) + unequal * Fraction(4, 9)
        result.append({"incident_bookings": total, "opposite_sector_bookings": unequal,
                       "nonzero_contrast_bookings": sum(r[1] for r in window),
                       "nonidentity_turn_bookings": sum(r[2] for r in window),
                       "mixed_marginal_expected_nonzero": str(expected)})
    return result


@cache
def tomography():
    # A qutrit effect P in the complete four-basis frame has dual P-I/4.
    dual = [[colour.density(basis[:, j]) - EYE / 4 for j in range(3)] for basis in BASES]
    weights = []
    for setting in SETTINGS:
        operators = [dual[k] for k in setting]
        weights.append([float(np.vdot(DET, tensor(triple) @ DET).real) for triple in product(*operators)])
    return np.asarray(weights)


def reader_a(counts):
    banks = np.array(counts)
    validate_banks(banks, 4)
    equal = [banks[:, DIGITS[:, i] == DIGITS[:, j]].sum(axis=1).tolist() for i, j in colour.PAIRS]
    distinct = banks[:, (DIGITS[:, 0] != DIGITS[:, 1]) & (DIGITS[:, 0] != DIGITS[:, 2])
                     & (DIGITS[:, 1] != DIGITS[:, 2])].sum(axis=1)
    radius = np.sqrt(np.log(N_PANELS * 16 / .005) / (2 * SHOTS))
    low = max(0., 1 - np.sum(equal) / (3 * SHOTS) - 4 * radius)
    high = min(1., min(distinct) / SHOTS + radius)
    return {"equal_counts_by_pair_by_basis": equal, "all_distinct_counts": distinct.tolist(),
            "determinant_interval": outward(low, high)}


def reader_b(counts):
    banks = np.array(counts)
    validate_banks(banks, len(SETTINGS))
    weights = tomography()
    estimate = (banks * weights).sum() / SHOTS
    half = np.sqrt(np.log(2 * N_PANELS / .005) * np.sum(np.ptp(weights, axis=1)**2) / (2 * SHOTS))
    return {"determinant_estimate": round(float(estimate), 8),
            "determinant_interval": outward(max(0., estimate-half), min(1., estimate+half))}


def validate_banks(banks, number):
    if banks.shape != (number, 27) or (banks < 0).any() or (banks.sum(axis=1) != SHOTS).any():
        raise ValueError("incomplete bank of ordered face readings")


def outward(lo, hi):
    return [float(np.floor(1e6 * lo) / 1e6), float(np.ceil(1e6 * hi) / 1e6)]


def detector(rho, frames, all_settings, rng):
    settings = SETTINGS if all_settings else [(i, i, i) for i in range(4)]
    counts = []
    for setting in settings:
        analyzer = tensor([r @ BASES[k] for r, k in zip(frames, setting, strict=True)])
        outcomes = (analyzer.conj().T @ rho @ analyzer).diagonal().real
        if min(outcomes) < -2e-12 or abs(sum(outcomes) - 1) > 2e-12:
            raise ArithmeticError("invalid face-outcome law")
        probabilities = np.maximum(0., outcomes)
        counts.append(rng.multinomial(SHOTS, probabilities / probabilities.sum()).tolist())
    reader = reader_b if all_settings else reader_a
    return {"tag_counts": counts, "reading": reader(counts)}


def assay(source, sites, words, steps, banks, rng_a, rng_b):
    rho = initial(source)
    arms = [EYE.copy() for _ in sites]
    cuts = []
    for n, ((a, b, labels, _), bank) in enumerate(zip(steps, banks, strict=True), 1):
        if source != "sphere product":
            for i, p in enumerate(sites):
                if p in (a, b) and not np.allclose(marginal(rho, i), EYE/3, rtol=0., atol=2e-13):
                    raise ArithmeticError("joint source gives a different pre-booking marginal")
        rotations = turns(labels, active(bank))
        events = [rotations[words[p]] if p in (a, b) else EYE for p in sites]
        joint = tensor(events)
        rho = joint @ rho @ joint.conj().T
        arms = [u @ r for u, r in zip(events, arms, strict=True)]
        if n in (42, 84):
            if n == 42 and source == "broken determinant":
                rho = lose_first_port(rho)
            if source != "sphere product":
                for p in range(3):
                    if not np.allclose(marginal(rho, p), EYE/3, rtol=0., atol=2e-13):
                        raise ArithmeticError("matched preparations have different local booking marginals")
            cuts.append({"after_bookings": n, "A": detector(rho, arms, False, rng_a),
                         "B": detector(rho, arms, True, rng_b)})
    return cuts


def reference(rng, count):
    words = ["".join(map(str, tags)) for tags in product(range(2), repeat=3) if sum(tags) == count]
    return dict(zip(words, rng.multinomial(SHOTS, [1/3]*3).tolist(), strict=True))


def run():
    seqs = np.random.SeedSequence(SEED).spawn(5)
    selection, booking, rng_a, rng_b, material = map(np.random.default_rng, seqs)
    archive = json.loads(sphere.EXCERPT.read_text())
    word = sphere.first_word(archive)
    faces, separated = sphere.selected_sites(word)
    words = word + [p["peer_sector"] for p in archive["peers"]]
    steps = sphere.steps(archive)
    actual = [[1, 1, sign] for _, _, _, sign in steps]
    mixed = live_log(steps, words, booking)
    recipes = list(product(("1", "2"), MODES))
    key, reports = {}, {}
    for index, choice in enumerate(selection.permutation(len(recipes))):
        count, source = recipes[choice]
        lot = f"F{index+1:02}"
        ports = (separated if source == "separated determinant" else faces)[count]
        tape = "archive" if source == "sphere product" else "rebooked"
        banks = actual if tape == "archive" else mixed
        key[lot] = {"source": source, "target_occupation": int(count), "booking_tape": tape}
        material_word = "".join(str(words[p]) for p in ports)
        refs = [reference(material, k) for k in (1, 2)]
        reports[lot] = {"ports": ports, "reported_sector_word": material_word,
                        "reference_histograms": refs,
                        "relative_material_readings": [material_word.count("1") - next(
                            w.count("1") for w, n in ref.items() if n) for ref in refs],
                        "effort_by_sweep": effort(steps, banks, ports, words),
                        "terminal_cuts": assay(source, ports, words, steps, banks, rng_a, rng_b)}
    return {"schema": "oph.mamenas_visser.nucleon_family.v1", "seed": SEED, "shots_per_bank": SHOTS,
            "law_sha256": sha256(Path(law.__file__).read_bytes()).hexdigest(),
            "sphere_excerpt_sha256": sha256(sphere.EXCERPT.read_bytes()).hexdigest(),
            "faces": faces, "separated_comparisons": separated, "word": word, "archive_cell": archive["cell"],
            "sphere_internal_polarization_clicks_by_cut_reader_port": sphere.archived_clicks(archive),
            "local_booking_columns": ["cell_port_a", "cell_or_peer_port_b", "ordered_generator_labels",
                                      "archive_aa_bb_ab", "rebooked_aa_bb_ab"],
            "local_bookings": [[a, b, labels, old, new] for (a, b, labels, _), old, new
                               in zip(steps, actual, mixed, strict=True)],
            "reports": reports, "source_key": key}


def validate(data):
    for lot, lab in data["reports"].items():
        source = data["source_key"][lot]["source"]
        positive = source in ("determinant", "separated determinant")
        for cut in lab["terminal_cuts"]:
            for name in ("A", "B"):
                interval = cut[name]["reading"]["determinant_interval"]
                if positive != (interval[0] > 1/3):
                    raise ValueError("the detector fails to distinguish the supplied determinant")
                if source in ("sphere product", "mixed product", "permutation mixture") and interval[1] >= 1/3:
                    raise ValueError("the source control is unresolved")
            expected = {"sphere product": 0, "mixed product": 1/27, "permutation mixture": 1/6,
                        "broken determinant": 1/9}.get(source, 1)
            if not all(cut[k]["reading"]["determinant_interval"][0] <= expected <=
                       cut[k]["reading"]["determinant_interval"][1] for k in ("A", "B")):
                raise ValueError("drawn intervals missed the precomputed fidelity")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--record", action="store_true")
    modes.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = run()
    validate(data)
    # One complete bank per physical line keeps the 27 ordered tags together.
    text = json.dumps(data, indent=2, allow_nan=False)
    text = re.sub(r"\[\n\s*((?:-?\d+,\n\s*)+-?\d+)\n\s*\]", lambda m: "[" + ", ".join(
        part.strip() for part in m.group(1).split(",")) + "]", text)
    text += "\n"
    if args.record:
        with RECEIPT.open("x") as file:
            file.write(text)
    elif text != RECEIPT.read_text():
        raise SystemExit("joint nucleon-family receipt differs")
    else:
        print("The two readers, both sweeps, and all maintenance records match.")


if __name__ == "__main__":
    main()

"""Replay the closed native-cycle outcome banks from the port and comparison rules."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
SEEDS = (301127, 301129)
SHOTS = 2**20
WINDINGS = (0, 1, 2, 3, -2, -1)
STOPS = (1, 2, 4)
TOLERANCE = math.sqrt(2 * math.log(2 * 1024 / 0.01) / SHOTS)
PHASES = {"X": 1, "Y": -1j}


def cycle():
    """Use the first Hamiltonian cycle in the carrier's published numbering."""
    edges = {tuple(sorted(edge)) for edge in law.LABELLING}
    sites = sorted({site for edge in edges for site in edge})

    def extend(path):
        if len(path) == len(sites):
            return path if tuple(sorted((path[0], path[-1]))) in edges else None
        for site in sites:
            if site not in path and tuple(sorted((path[-1], site))) in edges:
                found = extend((*path, site))
                if found is not None:
                    return found
        return None

    found = extend((sites[0],))
    if found is None or len(found) % 2:
        raise ValueError("the alternating matching requires an even native cycle")
    return found


def schedule(path, periods):
    # Site-vector coordinates follow the physical ports in the published cycle.
    size = len(path)
    return [(a, (a + 1) % size) for _ in range(periods) for parity in (1, 0)
            for a in range(parity, size, 2)]


def check_native_service(path):
    # Spin levels zero and one live in the same native triplet. Verify the
    # actual operator on both columns, including its action into all six levels.
    enrolled = np.eye(law.PORT_DIMENSION)[:, :2]
    for a, b in schedule(path, 1):
        keep, other = law.seam_kraus((path[a], path[b]), 0.0)
        if not np.array_equal(keep @ enrolled, enrolled) or np.any(other @ enrolled):
            raise ValueError("the booked material action disturbs an enrolled level")
    for left in (1, -1):
        for right in (1, -1):
            if np.clip(left + right - 2, 0, 2) != 0:
                raise ValueError("a positive live sign did not give a zero booking")


def mode(length, winding):
    q = 2 * np.pi * winding / (length // 2)
    return np.repeat(np.exp(1j * q * np.arange(length // 2)), 2) / math.sqrt(length)


def positive(psi, pair, comparison):
    # Swap a localized one-mark basis ket by interchanging its site indices.
    a, b = pair
    diff = (psi[a] - psi[b]) / 2
    avg = (psi[a] + psi[b]) / 2
    antisymmetric = 0.5j if comparison == "unsharp" else 0
    out = psi.copy()
    out[a], out[b] = avg + antisymmetric * diff, avg - antisymmetric * diff
    minus = 2 * (1 - abs(antisymmetric)**2) * abs(diff)**2
    return out, minus


def probabilities(weights):
    values = np.asarray(weights, dtype=float)
    if values.min() < -1e-13 or abs(values.sum() - 1) > 2e-13:
        raise ValueError("the physical dispositions do not sum to one")
    values = np.maximum(values, 0)
    return values / values.sum()


def record(rng, weights):
    p = probabilities(weights)
    events = rng.choice(len(p), 3, p=p)
    draws = rng.multinomial(SHOTS - len(events), p) + np.bincount(events, minlength=len(p))
    return {"counts": draws.tolist(), "first_three_trials": events.tolist()}


def space_bank(rng, source, axis):
    # First two adjacent dimer amplitudes in normalized equal-port readout bases.
    a, b = (source[:2].sum() / math.sqrt(2), source[2:4].sum() / math.sqrt(2))
    phase = PHASES[axis]
    signs = [abs(a + sign * phase * b)**2 / 2 for sign in (1, -1)]
    return record(rng, [*signs, 1 - sum(signs)])


def time_bank(rng, source, itinerary, comparison, axis):
    psi = source.copy()
    refused = []
    for pair in itinerary:
        psi, minus = positive(psi, pair, comparison)
        # Only the marked arm can produce a minus. Both paths were equally launched.
        refused.append(minus / 2)
    overlap = np.vdot(source, psi)
    phase = PHASES[axis]
    signs = [abs(1 + sign * phase * overlap)**2 / 4 for sign in (1, -1)]
    leakage = (np.vdot(psi, psi).real - abs(overlap)**2) / 2
    return record(rng, [*signs, leakage, *refused])


def localized_bank(rng, path, periods, arm):
    size = len(path)
    itinerary = schedule(path, periods)
    source = np.zeros(size, dtype=complex)
    source[:2] = 1 / math.sqrt(2)
    # A location monitor records its actual outcome once, after the first matching.
    # Other arms have a single trajectory with a quiet surviving release.
    paths = [(source, None)]
    head_failures = []
    tails = {}
    terminal = {}
    for step, pair in enumerate(itinerary):
        new_paths = []
        for psi, which in paths:
            if arm == "fresh":
                # The sacrificial comparison draws independent copies of the two
                # delivered marginals. Quiet services leave those marginals fixed.
                a, b = pair
                pa, pb = abs(source[a])**2, abs(source[b])**2
                overlap = pa * pb + (1 - pa) * (1 - pb)
                minus_p = (1 - overlap) / 2
                minus = np.vdot(psi, psi).real * minus_p
                updated = psi * math.sqrt(1 - minus_p)
            else:
                updated, minus = positive(psi, pair, "sharp")
            if which is None:
                head_failures.append(minus)
            else:
                tails.setdefault(which, []).append(minus)
            if arm == "location" and step + 1 == size // 2:
                for site in range(size):
                    one = np.zeros_like(updated)
                    one[site] = updated[site]
                    new_paths.append((one, site))
            else:
                new_paths.append((updated, which))
        paths = new_paths
    for psi, which in paths:
        terminal[which] = abs(psi)**2

    # Common terminal position counts are stored separately for ease of use. The
    # joint raw bank also retains every monitored location and first failing edge.
    weights = head_failures.copy()
    terminal_positions = []
    for which in terminal:
        weights.extend(tails.get(which, []))
        terminal_positions.append(len(weights))
        weights.extend(terminal[which].tolist())
    bank = record(rng, weights)
    bank["terminal_by_cycle_site"] = np.sum(
        [bank["counts"][start:start + size] for start in terminal_positions], axis=0).tolist()
    return bank


def contrast(bank):
    return (bank["counts"][0] - bank["counts"][1]) / SHOTS


def verify_gates(lab, size):
    for winding in WINDINGS:
        item = lab["modes"][str(winding)]
        q = 2 * math.pi * winding / (size // 2)
        for axis, predicted in (("X", math.cos(q)), ("Y", math.sin(q))):
            measured = contrast(item["spatial"][axis]) * size / 4
            if abs(measured - predicted) > TOLERANCE * size / 4:
                raise AssertionError("spatial winding calibration failed")
        factor = (1 + math.cos(q)) / 2
        for n in STOPS:
            bank = item["temporal"]["sharp"][str(n)]
            if abs(contrast(bank["X"]) - factor**n) > TOLERANCE or abs(contrast(bank["Y"])) > TOLERANCE:
                raise AssertionError("native non-oscillatory temporal prediction failed")
        if winding in (1, 2):
            c1 = contrast(item["temporal"]["sharp"]["1"]["X"])
            c2 = contrast(item["temporal"]["sharp"]["2"]["X"])
            lower = c2 - TOLERANCE - 2 * (abs(c1) + TOLERANCE)**2 + 1
            upper = c2 + TOLERANCE - 2 * max(abs(c1) - TOLERANCE, 0)**2 + 1
            item["cosine_residual_99"] = [round(lower, 8), round(upper, 8)]
            if lower <= 0:
                raise AssertionError("held cosine recurrence remains viable")
        if winding in (2, 3):
            bound = 0.30 if winding == 2 else 0.40
            if contrast(item["temporal"]["unsharp"]["1"]["Y"]) - TOLERANCE <= bound:
                raise AssertionError("changed-law phase gate failed")
    pulse = lab["localized"]
    home = lambda arm: sum(pulse[arm]["1"]["terminal_by_cycle_site"][:2]) / SHOTS
    away = lambda arm: sum(pulse[arm]["1"]["terminal_by_cycle_site"][2:]) / SHOTS
    if (away("sharp") - TOLERANCE <= 0.10 or home("sharp") - TOLERANCE <= 0.22 or
        away("fresh") + TOLERANCE >= 0.015 or home("location") + TOLERANCE >= 0.16):
        raise AssertionError("localized native transport or its controls failed")


def acquire():
    path = cycle()
    check_native_service(path)
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        lab = {"seed": seed, "modes": {}, "localized": {}}
        for winding in WINDINGS:
            source = mode(len(path), winding)
            spatial = {axis: space_bank(rng, source, axis) for axis in PHASES}
            temporal = {arm: {str(n): {axis: time_bank(rng, source, schedule(path, n), arm, axis)
                                       for axis in PHASES} for n in STOPS}
                        for arm in ("sharp", "unsharp")}
            lab["modes"][str(winding)] = {"spatial": spatial, "temporal": temporal}
        for arm in ("sharp", "fresh", "location"):
            lab["localized"][arm] = {str(n): localized_bank(rng, path, n, arm) for n in STOPS}
        verify_gates(lab, len(path))
        labs.append(lab)
    return {"schema": 1, "candidate": "Mamenas–Visser", "native_port_cycle": path,
            "shots_per_setting": SHOTS, "two_sided_99_family_radius": TOLERANCE,
            "prereg_sha256": hashlib.sha256((HERE / "PREREG.json").read_bytes()).hexdigest(),
            "labs": labs}


def verify_freeze():
    freeze = json.loads((HERE / "PREREG.json").read_text())
    for filename, expected in freeze["sha256_from_repository_root"].items():
        actual = hashlib.sha256((ROOT / filename).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"frozen source has changed: {filename}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group(required=True)
    options.add_argument("--check", action="store_true")
    options.add_argument("--write", action="store_true")
    args = parser.parse_args()
    verify_freeze()
    payload = json.dumps(acquire(), ensure_ascii=False, sort_keys=True, separators=(",", ":")) + "\n"
    target = HERE / "records.json"
    if args.write:
        target.write_text(payload)
    elif target.read_text() != payload:
        raise SystemExit("held records differ on replay")
    print("Verified 144 temporal banks, 24 spatial banks and 18 localized releases across two labs.")


if __name__ == "__main__":
    main()

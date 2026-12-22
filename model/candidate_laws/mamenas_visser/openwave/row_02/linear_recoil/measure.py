"""Compare signed kicks, charge positions and a supplied energy meter on an open rail."""

import argparse
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...row_20.comparison_green.instrument import one_contact
from ..common_recoil import __main__ as cyclic
from ..recoil_interference.measure import FORMATION, recovered, sphere, translated

HERE = Path(__file__).resolve().parent
SITES = np.arange(-2, 3)
STOPS = (0, 1, 2, 3, 6)
KICKS = (-1, 0, 1)
GRADIENT = math.pi / 4
SEEDS = (203551, 203569)
SHOTS = 2**24
FAMILY = 2**16
ERROR = math.sqrt(math.log(2 * FAMILY / .01) / (2 * SHOTS))
TOL = 1e-12
PACKET = np.array([1, 2, 3, 2, 1]) / math.sqrt(19)
GUIDE = -.5 * (np.eye(5, k=1) + np.eye(5, k=-1))
ARMS = ("posted", "retained", "coherent", "parked")
POINTER_PLUS = (1 + SITES / 2) / 2


def sampled(rng, probabilities):
    counts = np.array(cyclic.counts(rng, probabilities))
    assert np.max(abs(counts / SHOTS - probabilities)) < ERROR
    return counts


def xy(rng, z):
    counts = np.array([sampled(rng, [(1 + k) / 2, (1 - k) / 2])
                       for k in (z.real, z.imag)])
    estimate = complex(*((counts[:, 0] - counts[:, 1]) / SHOTS))
    return counts.tolist(), estimate


def exact_tagged_contacts(path, basis, waves):
    """Check the position reduction against the full-stock retained branches."""
    coordinate = np.arange(6**5).reshape((6,) * 5)
    marked = [np.take(coordinate, [3, 4, 5], axis=p).ravel() for p in range(5)]
    maps = []
    for a in range(4):
        b = a + 1
        edge = tuple(sorted(path[a:b + 1]))
        for which, word in ((0, (1, 0)), (1, (0, 1))):
            actual = one_contact(edge, *word, "delivered")
            allowed = 2 if which == 0 else 1
            np.testing.assert_allclose(actual[:, allowed], [.5, .5], atol=TOL, rtol=0)
        perm = coordinate.swapaxes(a, b).ravel()
        averaged = (np.eye(5) + np.eye(5)[:, np.array([b if j == a else a if j == b else j
                                                      for j in range(5)])]) / 2
        maps.append(averaged)
        for wave in waves:
            state = wave @ basis
            retained = ((state + state[perm]) / 2, (state - state[perm]) / 2)
            actual = np.array([sum(np.vdot(z[ix], z[ix]).real for z in retained) for ix in marked])
            np.testing.assert_allclose(actual, averaged @ abs(wave)**2, atol=TOL, rtol=0)
    return sum(maps) / len(maps)


def ranged_ports(precedent, path):
    rows = {tuple(row["edge"]): row for row in precedent if not row["cut"]}
    selected = [rows[edge] for a, b in zip(path, path[1:]) for edge in ((a, b), (b, a))]
    for row in selected:
        counts = np.array(row["private_by_reply"])
        assert counts.trace() > 0 and counts[0, 1] == counts[1, 0] == 0
        assert row["epochs"] == [0, 1, 2]
    return [{k: row[k] for k in ("edge", "epochs", "private_by_reply")} for row in selected]


def run():
    archive = (sphere.HERE / "formation.json.gz").read_bytes()
    assert sha256(archive).hexdigest() == FORMATION
    old = (cyclic.HERE / "records.json.gz").read_bytes()
    ranges = [{tuple(row["source"]): row["rod"] for row in lab["cells"]}
              for lab in json.loads(gzip.decompress(old))["stations"]]
    waves = [PACKET * np.exp(1j * k * GRADIENT * SITES) for k in KICKS]
    energy, directions = np.linalg.eigh(GUIDE)
    energy_laws = [abs(directions.conj().T @ wave)**2 for wave in waves]
    clocks = {t: expm(-1j * t * GUIDE) for t in STOPS}
    phase_reference = [np.exp(1j * k * GRADIENT) for k in KICKS]
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    rows = []
    summary = {"native_recoil_upper_edges_99": 0., "coherent_tick2_signed_drift_lower_edges_99": 2.,
               "guide_kick_energy_increment_99": [1., 0.], "energy_clock_max_quadrature_residual": 0.,
               "reader_max_center_difference_edges": 0., "gradient_error_rad_99": 0.}
    for level, region in json.loads(gzip.decompress(archive))["levels"].items():
        for cell in region["cells"]:
            if sum(sphere.clock.rest.sphere.first_word(cell)) != 1:
                continue
            port, ring, stocks = recovered(cell)
            path = ring[3:] + ring[:3]
            key = (level, cell["cell"], port)
            # Reorder both the labelled placements and the material tensor ports.
            basis = translated(stocks).reshape((5,) + (6,) * 5)
            basis = np.roll(basis.transpose(0, 4, 5, 1, 2, 3).reshape(5, -1), 2, axis=0)
            np.testing.assert_allclose(basis @ basis.conj().T, np.eye(5), atol=TOL, rtol=0)
            mix = exact_tagged_contacts(path, basis, waves)
            row = {"source": key, "path": path, "cut_contact": [path[-1], path[0]], "stations": []}
            for rng, precedent in zip(rngs, ranges, strict=True):
                lab = {"range": ranged_ports(precedent[key], path), "kicks": [], "clock_standard": {}}
                for t in STOPS:
                    lab["clock_standard"][t], _ = xy(rng, np.exp(.5j*t))
                pointer_reference = [sampled(rng, [p, 1-p]) for p in POINTER_PLUS]
                lab["pointer_standards"] = [tape.tolist() for tape in pointer_reference]
                measured_plus = np.array(pointer_reference)[:, 0] / SHOTS
                offset = np.max(abs(measured_plus - POINTER_PLUS)) + ERROR
                energy_counts = [sampled(rng, p) for p in energy_laws]
                means = np.array(energy_counts) @ energy / SHOTS
                for i, (kick, wave, expected_phase) in enumerate(zip(KICKS, waves, phase_reference, strict=True)):
                    calibration = [xy(rng, expected_phase) for _ in range(4)]
                    for _, z in calibration:
                        bound = math.asin(2 * math.sqrt(2) * ERROR / abs(z))
                        assert abs(np.angle(z) - kick * GRADIENT) < bound
                        summary["gradient_error_rad_99"] = max(summary["gradient_error_rad_99"],
                                                               abs(np.angle(z) - kick * GRADIENT) + bound)
                    item = {"gradient": [tape for tape, _ in calibration],
                            "guide_energy": energy_counts[i].tolist(), "stops": {}}
                    if kick:
                        increment = means[i] - means[1]
                        uncertainty = 2 * ERROR * abs(energy).sum()
                        bounds = summary["guide_kick_energy_increment_99"]
                        bounds[0] = min(bounds[0], increment - uncertainty)
                        bounds[1] = max(bounds[1], increment + uncertainty)
                    for t, u in clocks.items():
                        moved = u @ wave
                        expected_clock = np.vdot(wave, moved)
                        clock, read = xy(rng, expected_clock)
                        forecast = np.dot(energy_counts[i] / SHOTS, np.exp(-1j*t*energy))
                        residual = max(abs((forecast - read).real), abs((forecast - read).imag))
                        assert residual < (len(energy) + 2) * ERROR + TOL
                        summary["energy_clock_max_quadrature_residual"] = max(
                            summary["energy_clock_max_quadrature_residual"], residual)
                        outcomes = {"guide_clock": clock}
                        posted = abs(wave)**2
                        retained = np.linalg.matrix_power(mix, t) @ posted
                        np.testing.assert_allclose(posted, abs(waves[1])**2, atol=TOL, rtol=0)
                        np.testing.assert_allclose(retained, np.linalg.matrix_power(mix, t) @ abs(waves[1])**2,
                                                   atol=TOL, rtol=0)
                        for arm, p in zip(ARMS, (posted, retained, abs(moved)**2, posted), strict=True):
                            expected_center = p @ SITES
                            image = sampled(rng, p)
                            pointer = sampled(rng, [p @ POINTER_PLUS, p @ (1 - POINTER_PLUS)])
                            centers = [image @ SITES / SHOTS, 2 * (pointer[0] - pointer[1]) / SHOTS]
                            errors = [abs(SITES).sum() * ERROR, 4 * (ERROR + offset)]
                            summary["reader_max_center_difference_edges"] = max(
                                summary["reader_max_center_difference_edges"], abs(centers[0] - centers[1]))
                            for center, error in zip(centers, errors, strict=True):
                                assert abs(center - expected_center) < error + TOL
                                if arm in ("posted", "retained"):
                                    name = "native_recoil_upper_edges_99"
                                    summary[name] = max(summary[name], abs(center) + error)
                                if arm == "coherent" and t == 2 and kick:
                                    name = "coherent_tick2_signed_drift_lower_edges_99"
                                    summary[name] = min(summary[name], kick * center - error)
                            if (arm == "parked" or not kick):
                                assert abs(expected_center) < TOL
                            outcomes[arm] = {"image": image.tolist(), "pointer": pointer.tolist()}
                        item["stops"][t] = outcomes
                    lab["kicks"].append(item)
                row["stations"].append(lab)
            rows.append(row)
    assert len(rows) == 18
    assert len(rows) * 2 * (5 * 4 + 5 * 2 + 3 * (4 * 4 + 5 + 5 * (4 + 4 * 7))) < FAMILY
    assert summary["coherent_tick2_signed_drift_lower_edges_99"] > .1
    assert summary["guide_kick_energy_increment_99"][0] > 0
    return {"formation_sha256": FORMATION, "ranging_receipt_sha256": sha256(old).hexdigest(),
            "seeds": SEEDS, "starts_per_bank": SHOTS, "categorical_error_99": ERROR, "kicks": KICKS,
            "guide_energy_outcomes": energy.round(13).tolist(),
            "summary": {k: np.round(v, 12).tolist() for k, v in summary.items()}, "donors": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    path = HERE / "records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("Open-rail recoil records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()

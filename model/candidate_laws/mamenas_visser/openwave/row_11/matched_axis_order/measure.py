"""Compare observer order records in fixed charged-orbital analyzers."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...row_24.current_coincidence.measure import bank
from ..heralded_parent_order import measure as prior

HERE = Path(__file__).resolve().parent
FACE = prior.FACE
HELD = prior.held
TOL = 1e-12
FAMILY = 2**14
SHOTS = 2**31
CALIBRATION_SHOTS = 2**28
SEEDS = (112481, 112487)
ARMS = ("coherent", "flag_before_final")


def instrument(states, turns, analyzer, arm):
    start = np.einsum("a,b,c->abc", *states)
    rows = []
    for sign in FACE.WORDS:
        waves = FACE.run_word(start, sign, turns, arm)
        records = HELD.record(waves, analyzer)
        path_records = HELD.record(FACE.paths(states, sign, turns, arm), analyzer)
        np.testing.assert_allclose(records, path_records, atol=TOL, rtol=0)
        np.testing.assert_allclose(records[9:], 0, atol=TOL, rtol=0)
        rows.append(records)
    table = np.array(rows)
    np.testing.assert_allclose(table.sum(), 1, atol=TOL, rtol=0)
    return table


def flagged_forecast(prepare, receive, turns):
    result = np.zeros((3, 3))
    for word in FACE.WORDS:
        first, middle, final = (turns[tick, sign][3:, 3:] for tick, sign in enumerate(word))
        early = receive.conj().T @ final @ first @ prepare
        late = receive.conj().T @ final @ middle @ first @ prepare
        result += (2 * abs(early.T)**2 + abs(late.T)**2) / 64
    return result


def dephased_receiver(states, turns, prepare, receive, arm):
    """Explicitly record and forget the first reader's line at the terminal port."""
    start = np.einsum("a,b,c->abc", *states)
    terminal = 2
    arrivals = []
    for sign in FACE.WORDS:
        counts = np.zeros(3)
        for wave in FACE.run_word(start, sign, turns, arm):
            block = np.moveaxis(FACE.locate(wave, terminal), terminal, 0).reshape(3, 9)
            for ray in prepare.T:
                projector = np.outer(ray, ray.conj())
                counts += (abs(receive.conj().T @ projector @ block)**2).sum(axis=1)
        arrivals.append(counts)
    return np.array(arrivals)


def face_banks(material, prepare, rng):
    attempts = []
    accepted = np.zeros(3, dtype=np.int64)
    for source, stock in material:
        probabilities = abs(prepare.conj().T @ stock[3:])**2
        tape = np.array([bank(rng, probabilities, SHOTS) for _ in range(3)])
        accepted += tape.diagonal()
        attempts.append({"source": source, "requested_by_measured": tape.tolist()})
    return attempts, accepted


def observe(effects, source, accepted, rng):
    records = []
    hits = []
    for count, effect in zip(accepted, effects, strict=True):
        emissions = bank(rng, source, int(count))
        tape = np.array([bank(rng, effect, int(n)) for n in emissions[:, 1, 2]])
        assert tape.sum() == emissions[:, 1, 2].sum()
        records.append({"emission": emissions.tolist(), "outcomes": tape.tolist()})
        hits.append(tape[:, :, 6:9].sum(axis=(0, 1)))
    return np.array(hits) / accepted[:, None], records


def compare_transfer(direct, matched, calibration, calibration_radius):
    measured = np.array(matched["frequencies"])
    matched_radius = np.array(matched["radius_99"])[:, None]
    transfer = calibration / CALIBRATION_SHOTS
    residual = np.array(direct["frequencies"]) - measured @ transfer
    radius = (np.array(direct["radius_99"])[:, None]
              + matched_radius * transfer.sum(axis=0)
              + calibration_radius * (measured.sum(axis=1)[:, None] + 3 * matched_radius))
    return {"direct_minus_dephased": residual.tolist(), "radius_99": radius.tolist()}


def run():
    usb = (HELD.HERE / "sources.json.gz").read_bytes()
    archives = json.loads(gzip.decompress(usb))["levels"]
    (modes, _), (charged, _) = FACE.references()[0]
    bases = {"cartesian": np.eye(3), "circular": charged[3:]}
    for basis in bases.values():
        np.testing.assert_allclose(basis.conj().T @ basis, np.eye(3), atol=TOL, rtol=0)

    _, admission, emitted, source = HELD.actual_source("emitted")
    np.testing.assert_allclose(emitted, np.outer(modes[:, 2], modes[:, 2].conj()), atol=TOL, rtol=0)
    np.testing.assert_allclose(admission, source[:, 1, 2], atol=TOL, rtol=0)
    turns = {(tick, sign): sum(FACE.law.seam_kraus(tuple(FACE.PORTS[p] for p in pair),
                                                 np.sqrt(2) if sign < 0 else 0))
             for tick, pair in enumerate(FACE.PAIRS) for sign in FACE.SIGNS}
    incidents = {"emitted": modes[:, 2], "axial": modes[:, 1]}
    effects = {}
    expected = {}
    calibrations = {a: {b: abs((receive.conj().T @ prepare).T)**2
                        for b, receive in bases.items()} for a, prepare in bases.items()}
    excesses = []
    for mode, incident in incidents.items():
        for arm in ARMS:
            for p, source_basis in bases.items():
                states = [(np.pad(ray, (3, 0)), incident, modes[:, 1]) for ray in source_basis.T]
                by_reader = {r: np.array([instrument(stock, turns, receiver, arm) for stock in states])
                             for r, receiver in bases.items()}
                for r, law in by_reader.items():
                    key = (mode, arm, p, r)
                    effects[key] = law
                    matrix = law[:, :, 6:9].sum(axis=1) * sum(admission)
                    expected[key] = matrix
                    if arm == "flag_before_final":
                        forecast = flagged_forecast(bases[p], bases[r], turns) * sum(admission)
                        np.testing.assert_allclose(matrix, forecast, atol=TOL, rtol=0)
                    if p == r:
                        continue
                    direct = law[:, :, 6:9]
                    forecast = by_reader[p][:, :, 6:9] @ calibrations[p][r]
                    projected = np.array([dephased_receiver(stock, turns, bases[p], bases[r], arm)
                                          for stock in states])
                    np.testing.assert_allclose(projected, forecast, atol=TOL, rtol=0)
                    excesses.append({"mode": mode, "arm": arm, "prepare": p, "read": r,
                                     "per_parent_start_signed_residual": ((direct - forecast)
                                                                           * sum(admission)).tolist()})
    old = json.loads(gzip.decompress((prior.HERE / "records.json.gz").read_bytes()))["exact"]
    for mode, arm in product(incidents, ARMS):
        np.testing.assert_allclose(expected[mode, arm, "cartesian", "cartesian"],
                                   old[mode][arm]["frequencies"], atol=TOL, rtol=0)
    levels = {}
    calibration_radius = float(np.sqrt(np.log(2 * FAMILY / .01) / (2 * CALIBRATION_SHOTS)) + TOL)
    for level, windows in archives.items():
        material = []
        for window in windows:
            for cell in window["donors"]:
                port, _, stocks = FACE.recovered(cell)
                material.append(([level, cell["cell"], port], stocks[0]))
        stations = []
        for seed in SEEDS:
            prep_rng, read_rng, cal_rng = map(np.random.default_rng,
                                             np.random.SeedSequence([seed, int(level)]).spawn(3))
            calibrated = {(p, r): np.array([bank(cal_rng, row, CALIBRATION_SHOTS)
                                            for row in calibrations[p][r]])
                          for p, r in product(bases, repeat=2) if p != r}
            for (p, r), counts in calibrated.items():
                assert np.all(abs(counts / CALIBRATION_SHOTS - calibrations[p][r]) < calibration_radius)
            settings = {}
            for key, effect in effects.items():
                mode, arm, p, r = key
                attempts, accepted = face_banks(material, bases[p], prep_rng)
                frequencies, records = observe(effect, source, accepted, read_rng)
                radii = np.sqrt(np.log(2 * FAMILY / .01) / (2 * accepted)) + TOL
                assert np.all(abs(frequencies - expected[key]) < radii[:, None])
                directions = prior.comparison(frequencies, radii) if p == r else None
                settings["/".join(key)] = {"parent_records": attempts,
                                           "accepted_parent_starts": accepted.tolist(),
                                           "outcomes": records, "frequencies": frequencies.tolist(),
                                           "radius_99": radii.tolist(), "common_label_order": directions}
            transfers = {}
            for mode, arm, p, r in effects:
                if p != r:
                    key = "/".join((mode, arm, p, r))
                    matched = settings["/".join((mode, arm, p, p))]
                    transfers[key] = compare_transfer(settings[key], matched, calibrated[p, r],
                                                       calibration_radius)
            stations.append({"seed": seed, "settings": settings,
                             "cross_calibration": {"/".join(k): a.tolist() for k, a in calibrated.items()},
                             "crossed_basis_residuals": transfers})
        levels[level] = stations
    assert len(levels) * len(SEEDS) * (len(effects) + len(calibrated)) * 9 <= FAMILY
    exact = {}
    for key, frequencies in expected.items():
        _, _, p, r = key
        exact["/".join(key)] = (prior.comparison(frequencies, np.full(3, TOL)) if p == r
                                else {"frequencies": frequencies.tolist()})
    return {"source_sha256": sha256(usb).hexdigest(), "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "shots_per_parent_setting": SHOTS, "shots_per_calibration": CALIBRATION_SHOTS,
            "calibration_radius_99": calibration_radius, "family": FAMILY, "ports": FACE.PORTS,
            "contact_words": FACE.WORDS, "calibration": {p: {r: m.tolist() for r, m in mats.items()}
                                                        for p, mats in calibrations.items()},
            "exact": exact, "crossed_basis_control": excesses, "levels": levels}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    records = HELD.encoded(result)
    path = HERE / "records.json.gz"
    if args.write:
        with path.open("xb") as archive:
            archive.write(gzip.compress(records, mtime=0))
    elif gzip.decompress(path.read_bytes()) != records:
        raise SystemExit("Matched-axis order records differ")
    for key, exact in result["exact"].items():
        if "arrows" in exact:
            print(key, exact["arrows"], exact["rankings"])


if __name__ == "__main__":
    main()

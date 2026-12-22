"""Compare two individual neutral detectors and the work record on retained faces."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...clock_readout import signed_error
from ...row_02.charged_gateway_phase import measure as gateway
from ...row_02.gateway_exit_continuation.measure import full_turn
from ...row_09.current_attachment.__main__ import actual_source
from ...row_09.native_energy_transfer.__main__ import gap_read, references
from ...row_24.current_coincidence import coherent_arrival as face
from ..held_daughter_order import extract as held
from ..native_face_census.measure import faces
from ..terminal_impulse_daughter import measure as impulse

HERE = Path(__file__).resolve().parent
SHOTS = 2**23
SEEDS = (232321, 232337)
FAMILY = 2**19
SIDE = 11
TOL = 3e-12
MODES = np.column_stack([rays for rays, _ in references()[0]])
RUNG_M, RUNG_N = np.r_[np.zeros(3, int), np.arange(3)], np.r_[np.arange(3), np.zeros(3, int)]
TOTAL = tuple(np.indices((6, 6, 6)))
M, N = (sum(weights[axis] for axis in TOTAL) for weights in (RUNG_M, RUNG_N))
CHARGED, LEFT, RIGHT = np.indices((3, 3, 3))
PREPARED = ("active", "idle")


def counts(rng, probabilities):
    law = np.maximum(probabilities, 0.)
    law[law < 1e-23] = 0.
    assert abs(law.sum()-1) < TOL
    return rng.multinomial(SHOTS, (law/law.sum()).ravel()).reshape(probabilities.shape)


def phase_pointer(shift):
    sites = np.arange(SIDE)
    punched = np.exp(2j*np.pi*shift*sites/SIDE)/np.sqrt(SIDE)
    bins = abs(np.fft.fft(punched, norm="ortho"))**2
    np.testing.assert_allclose(bins, np.eye(SIDE)[shift % SIDE], atol=TOL, rtol=0)
    assert (int(bins.argmax())+SIDE//2)%SIDE-SIDE//2 == shift
    return bins


def calibrate(rng):
    levels = [gap_read(rng, rays) for rays, _ in references()[0]]
    gaps = [row["positive_gap_interval_99"] for row in levels]
    for (rays, levels0), (lo, hi) in zip(references()[0], gaps, strict=True):
        del rays
        assert lo < levels0[1] < hi
    assert gaps[0][0] > 2*gaps[1][1]
    work = [[counts(rng, phase_pointer(i)).tolist() for i in range(-bound, bound+1)]
            for bound in (2, 4)]
    rotors = impulse.local_standards()
    pointer = {str(p): abs(impulse.rotor_product(rotors[p]))**2 for p in impulse.POLARITIES}
    for matrix in pointer.values():
        np.testing.assert_allclose(matrix.sum(axis=-1), 1, atol=TOL, rtol=0)
    rotor_calibration = {p: [counts(rng, law).tolist() for law in matrix]
                         for p, matrix in pointer.items()}
    return levels, work, rotor_calibration, pointer


@cache
def turn_table(ports, active):
    turns = {}
    for tick, (a, b) in enumerate(face.PAIRS):
        edge = tuple(sorted((ports[a], ports[b])))
        for sign in (1, -1):
            matrix = full_turn(edge, "-" if active and sign == -1 else "+")
            turns[tick, sign] = MODES.conj().T @ matrix @ MODES if active and sign == -1 else np.eye(6)
    return turns


def initial(parent, clear):
    data = np.zeros((6, 6, 6), complex)
    data[(parent+3, *clear)] = 1.
    return data


def terminal(wave):
    tables = []
    for mark in range(3):
        read = np.moveaxis(face.locate(wave, mark), mark, 0)
        tables.append(abs(read)**2)
    probabilities = np.array(tables)
    np.testing.assert_allclose(probabilities.sum(), np.vdot(wave, wave).real, atol=TOL, rtol=0)
    return probabilities


@cache
def law(ports, parent, clear=(0, 0), active=True):
    word = initial(parent, clear)
    turns = turn_table(ports, active)
    tables = np.array([terminal(face.run_word(word, signs, turns, "coherent")[0])
                       for signs in face.WORDS])
    np.testing.assert_allclose(tables.sum(), 1, atol=TOL, rtol=0)
    if not active:
        assert tables[..., np.arange(3) != parent, :, :].sum() < TOL
        assert np.sum(tables[:, :, :, LEFT[0]+RIGHT[0] != sum(clear)]) < TOL
    return tables


def gauge_audit(ports):
    """Apply each controlled unitary on a coherent work-Fourier standard."""
    turns = turn_table(ports, True)
    for parent in (0, 1, 2):
        for theta, phi in ((2*np.pi/SIDE, 4*np.pi/SIDE), (6*np.pi/SIDE, 8*np.pi/SIDE)):
            phase = np.exp(1j*(theta*M + phi*N))
            for signs in face.WORDS:
                clean = initial(parent, (0, 0))
                metered = clean.copy()
                for tick, (pair, sign) in enumerate(zip(face.PAIRS, signs, strict=True)):
                    matrix = turns[tick, sign]
                    clean = face.turn((clean+sign*clean.swapaxes(*pair))/2, pair, matrix)
                    projected = (metered+sign*metered.swapaxes(*pair))/2
                    metered = phase.conj()*face.turn(phase*projected, pair, matrix)
                expected = np.exp(1j*theta*parent)*phase.conj()*clean
                np.testing.assert_allclose(metered, expected, atol=TOL, rtol=0)


def neutral_control(rng, ports, hot):
    _, admission, rho, _ = actual_source("emitted")
    assert abs(np.sum(admission)-.5) < TOL
    diag = np.diag(MODES.conj().T @ rho @ MODES).real
    level = int(np.argmax(diag))
    assert level in (1, 2) and diag[level] > 1-TOL
    clear = (level, 0) if hot == 1 else (level, level)
    source = float(sum(admission))**hot
    table = law(ports, 1, clear, False)
    record = counts(rng, np.r_[1-source, source*table.ravel()])
    observed = record[1:].reshape(table.shape)
    direct = observed.sum(axis=(0, 1, 2))
    assert int(direct[1:, 1:].sum()) == (0 if hot == 1 else int(observed.sum()))
    return {"prepared_neutral_rungs": clear, "source_refused_then_sign_and_material": record.tolist()}


def detector_codes(meter, polarity):
    rotors = meter[str(polarity)].argmax(axis=-1)
    return {
        str(p): [(*impulse.READINGS[int(rotors[site])],
                  int(phase_pointer(p-charged).argmax()),
                  int(phase_pointer(-(left+right)).argmax()))
                 for site, charged, left, right in np.ndindex(3, 3, 3, 3)]
        for p in range(3)
    }


def observe(rng, donor, port, ports):
    raw_mark = np.r_[np.zeros(3), gateway.material(donor, port, 1)]
    prepared = abs(MODES[:, 3:].conj().T @ raw_mark)**2
    cases = {}
    for parent, accepted in enumerate(prepared):
        rows = {}
        for mode in PREPARED:
            probability = law(ports, parent, active=mode == "active")
            counts0 = counts(rng, np.r_[1-accepted, accepted*probability.ravel()])
            visits = counts0[1:].reshape(probability.shape)
            pair = visits[:, 1:, :parent, 1:, 1:]
            found = int(pair.sum())
            if mode == "idle":
                assert found == 0 and not visits[..., 1:, :].any() and not visits[..., :, 1:].any()
            rows[mode] = {"raw": counts0.tolist(), "transferred_lower_and_two_positive": found,
                          "admitted": int(visits.sum())}
        cases[str(parent)] = rows
    return cases


def run():
    raw = (held.HERE/"sources.json.gz").read_bytes()
    old = json.loads(gzip.decompress(raw))
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    calibration = [calibrate(rng) for rng in labs]
    all_ports = {p: faces(p)[0] for p in range(12)}
    for ports in all_ports.values():
        gauge_audit(ports)
    entries = {}
    for level, windows in old["levels"].items():
        entries[level] = []
        for window in windows:
            for donor in window["donors"]:
                word = gateway.recoil.sphere.clock.rest.sphere.first_word(donor)
                assert sum(word) == 1
                port = word.index(1)
                ports = all_ports[port]
                entries[level].append({"source": [level, donor["cell"], port], "face": ports,
                                       "stations": [observe(rng, donor, port, ports) for rng in labs]})
    controls = [[neutral_control(rng, all_ports[0], k) for k in (1, 2)] for rng in labs]
    rows = [bank["active"] for level in entries.values() for donor in level
            for station in donor["stations"] for bank in station.values()]
    supplied = [2*levels[0]["positive_gap_interval_99"][0]-2*levels[1]["positive_gap_interval_99"][1]
                for levels, *_ in calibration]
    summary = {"donors": sum(map(len, entries.values())),
               "active_admitted": sum(x["admitted"] for x in rows),
               "active_two_neutral_lower_transfer": sum(x["transferred_lower_and_two_positive"] for x in rows),
               "cold_two_neutral_lower_transfer": 0,
               "min_work_for_any_two_new_collectors": min(supplied)}
    assert summary["donors"] == 240 and summary["active_two_neutral_lower_transfer"] > 0
    assert summary["min_work_for_any_two_new_collectors"] > 0
    assert signed_error(SHOTS, FAMILY) < .003
    return {"source_sha256": sha256(raw).hexdigest(), "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "shots": SHOTS, "seeds": SEEDS, "terminal_axes": ["sign_word", "mark_site", "marked_rung",
                                                              "first_clear_slot_rung", "second_clear_slot_rung"],
            "signed_meter_order": ["site_0_rotor", "site_1_rotor", "site_2_rotor",
                                   "marked_work_store_bin", "neutral_work_store_bin"],
            "calibration": [
                dict(energy=c[0], work=c[1], impulses=c[2], polarity=p, detector_codes=detector_codes(c[3], p))
                for c, p in zip(calibration, impulse.POLARITIES, strict=True)],
            "neutral_controls": controls, "summary": summary, "records": entries}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    encoded = held.encoded(result)
    path = HERE/"records.json.gz"
    if args.write:
        with path.open("xb") as output:
            output.write(gzip.compress(encoded, compresslevel=6, mtime=0))
    elif gzip.decompress(path.read_bytes()) != encoded:
        raise SystemExit("Two-collector work records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()

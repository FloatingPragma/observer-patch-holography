"""Check the registered charge routes on released faces with a calibrated charge profile."""
import argparse
import json
from functools import cache
import gzip
from hashlib import sha256
from itertools import product

import numpy as np

from ...observer_metrology.charge_radius import __main__ as radius
from ...observer_metrology.charge_radius.instrument import material, source, sphere
from .coherent_arrival import PAIRS, SECTORS
from .measure import HERE, law

WORDS = tuple(product((0, 1), repeat=3))
BANK = radius.HERE / "counts.json.gz"


def sectors(waves):
    """Complete sharp charge census in port order."""
    return np.array([sum(np.linalg.norm(wave[tuple(SECTORS[b] for b in word)])**2
                         for wave in waves) for word in WORDS])


def charge_report(probabilities):
    """Read sector occupation indirectly with independent isotropic probes."""
    marks = probabilities @ np.array(WORDS)
    mass = probabilities.sum()
    minus_clear = mass/2 - (mass - marks)/6
    minus_marked = mass/2 - marks/6
    indirect = mass/2 + 3 * (minus_clear - minus_marked)
    np.testing.assert_allclose(indirect, marks, atol=1e-12, rtol=0)
    return indirect - mass/3


@cache
def operators(edge, active):
    return law.seam_kraus(edge, np.sqrt(2) if active else 0)


def registered(waves, pair, edge, active):
    """Use both local registered Kraus branches at each endpoint."""
    for wave in waves:
        for left, right in product(operators(edge, active), repeat=2):
            out = np.moveaxis(np.tensordot(left, wave, axes=(1, pair[0])), 0, pair[0])
            out = np.moveaxis(np.tensordot(right, out, axes=(1, pair[1])), 0, pair[1])
            if np.any(out):
                yield out


def signed(waves, pair, sign):
    return [(wave + sign * wave.swapaxes(*pair))/2 for wave in waves]


def sector_records(waves):
    for wave in waves:
        for word in WORDS:
            index = tuple(SECTORS[b] for b in word)
            out = np.zeros_like(wave)
            out[index] = wave[index]
            yield out


def final_reader(waves):
    return np.array([sectors(signed(waves, PAIRS[-1], sign)) for sign in (1, -1)])


def one_face(tape, archive_row, ports, word):
    minority = 2 - sum(word)
    start_port = next(p for p in ports if word[ports.index(p)] == minority)
    order = (start_port, *sorted(set(ports) - {start_port}))
    start_word = (minority, 1-minority, 1-minority)
    target_word = (1-minority, 1-minority, minority)
    start = WORDS.index(start_word)
    target = WORDS.index(target_word)
    routes = [start, target]
    stocks = []
    for port, sector in zip(order, start_word, strict=True):
        rotor, _ = material(tape, port, sector, np.sqrt(2))
        ray = np.zeros(6)
        ray[SECTORS[sector]] = rotor.real[:, 0]
        stocks.append(ray)
    wave = np.einsum("i,j,k->ijk", *stocks)
    initial = sectors([wave])
    np.testing.assert_allclose(initial, np.eye(len(WORDS))[start], atol=1e-12, rtol=0)
    charge = charge_report(initial)
    np.testing.assert_allclose(charge, np.array(start_word) - 1/3, atol=1e-12, rtol=0)

    stages = {(): [wave]}
    for tick, pair in enumerate(PAIRS, 1):
        edge = tuple(order[p] for p in pair)
        stages = {(*prefix, active): list(registered(waves, pair, edge, active))
                  for prefix, waves in stages.items() for active in (0, 1)}
        for waves in stages.values():
            actual = sectors(waves)
            np.testing.assert_allclose(actual, initial, atol=1e-12, rtol=0)
            np.testing.assert_allclose(charge_report(actual), charge, atol=1e-12, rtol=0)
            if tick == 2:
                diagnostic = final_reader(waves)
                np.testing.assert_allclose(diagnostic[:, target], [.25, .25], atol=1e-12, rtol=0)
                np.testing.assert_allclose(diagnostic, final_reader(list(sector_records(waves))),
                                           atol=1e-12, rtol=0)

    coherent = signed(signed([wave], PAIRS[0], 1), PAIRS[1], 1)
    split = list(sector_records(coherent))
    for active in (0, 1):
        booked = list(registered(coherent, PAIRS[0], order[:2], active))
        flagged_booking = list(registered(split, PAIRS[0], order[:2], active))
        np.testing.assert_allclose(final_reader(booked), final_reader(flagged_booking),
                                   atol=1e-12, rtol=0)
    arrival = final_reader(coherent)
    flagged = final_reader(split)
    prefinal = sectors(coherent)
    overlap = float(abs(np.vdot(stocks[1], stocks[2]))**2)
    np.testing.assert_allclose(prefinal[routes], [(2 + 2*overlap)/16, 1/16],
                               atol=1e-12, rtol=0)
    np.testing.assert_allclose(arrival[:, target], [(5 + 4*overlap)/64, 1/64],
                               atol=1e-12, rtol=0)
    np.testing.assert_allclose(flagged[:, target], (3 + 2*overlap)/64, atol=1e-12, rtol=0)
    np.testing.assert_allclose([arrival.sum(), flagged.sum()], prefinal.sum(),
                               atol=1e-12, rtol=0)
    return {"origin": [archive_row[key] for key in ("level", "cell", "root")],
            "ports": order, "input_word": start_word, "charge_readings": charge.tolist(),
            "registered_stays": True, "majority_overlap": overlap,
            "retained_prefinal": prefinal.tolist(), "retained_final": arrival.tolist(),
            "flagged_final": flagged.tolist()}


def run():
    cells, digest = source()
    raw = gzip.decompress(BANK.read_bytes())
    bank = json.loads(raw)
    reference = json.loads((radius.HERE / "results.json").read_bytes())
    assert digest == bank["input_sha256"] == reference["input_sha256"]
    assert sha256(raw).hexdigest() == reference["raw_sha256"]
    faces = {"one_mark": [], "two_mark": []}
    refusals = {"one_mark": [], "two_mark": []}
    for row, archive_row in zip(cells, bank["cells"], strict=True):
        assert all(row[key] == archive_row[key] for key in ("level", "cell", "root"))
        word = sphere.first_word(row)
        tape = sphere.steps(row)
        for species, cohort in (("neutron", "one_mark"), ("proton", "two_mark")):
            record = archive_row["faces"][species]
            if "reason" in record:
                refusals[cohort].append({key: archive_row[key] for key in ("level", "cell", "root")})
                continue
            ports = record["ports"]
            actual = [word[p] for p in ports]
            assert actual == record["marks"]
            faces[cohort].append(one_face(tape, archive_row, ports, actual))
    return {"archive_sha256": digest, "calibration_bank_sha256": sha256(raw).hexdigest(),
            "registered_contrasts": [0, float(np.sqrt(2))], "registered_settings_per_face": 8,
            "word_order": WORDS, "independent_calibrations": [lab["calibration"] for lab in reference["labs"]],
            "faces": faces, "refusals": refusals}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    data = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    path = HERE / "extended_routes.json"
    if parser.parse_args().write:
        path.write_text(data)
    elif data != path.read_text():
        raise SystemExit("Extended charge route records differ")

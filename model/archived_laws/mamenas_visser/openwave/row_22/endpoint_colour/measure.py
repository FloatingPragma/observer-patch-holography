"""Resolve the centre-twist records of the actual enrolled parity pins and vacancy control."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ..flux_work import contacts
from ..flux_work.geometry import Cell, geometry
from ..native_twist.__main__ import I, IDX, SWAP, Z, exchange

HERE = Path(__file__).resolve().parent
STOCK = HERE.parent / "flux_work" / "RECORDS.json"
SCREENING = HERE.parent / "mobile_screening" / "results.json"
SHOTS = 2**18
# One signed contrast per setting. Reserve room for both stations, roles, and controls.
EPS = math.sqrt(2 * math.log(2 * 4096 / .01) / SHOTS)


def embedded(mat, sector):
    out = np.zeros((6, 6), complex)
    out[3*sector:3*sector+3, 3*sector:3*sector+3] = mat
    return out


def stock_source(bank):
    """Recover the same endpoint and its comparison blank from the archived posting."""
    minus = bank["charged_runs"][0]["minus"]
    posted = math.sqrt(2 * (2*minus[2] - minus[0] - minus[1]) / contacts.PILOTS)
    assert abs(posted - bank["charged_runs"][0]["s"]) < 1e-11
    clear_turn, pin_turn = contacts.rotate(posted)
    frame, _ = contacts.eigensystem(clear_turn)
    pin_frame, _ = contacts.eigensystem(pin_turn)
    # Exact design weights: archived output numbers are rounded for portability.
    _, purity, population = contacts.initial_purity()
    np.testing.assert_allclose(population, bank["charged_population"], atol=1e-11, rtol=0)
    pin = pin_frame @ np.diag(population) @ pin_frame.conj().T
    blank = frame[:, :2] @ frame[:, :2].conj().T / 2
    assert abs(np.trace(pin @ pin).real - purity) < 1e-12
    return posted, pin, blank, pin_turn


def contact_banks(pin, blank, posted, reverse):
    charged, clear = embedded(pin, 1), embedded(blank, 0)
    rho = np.kron(clear, charged) if reverse else np.kron(charged, clear)
    operators = law.seam_kraus(contacts.EDGE, posted)
    unitary = np.kron(sum(operators), sum(operators))
    outputs = {}
    worst = 0.
    for k in (-1, 0, 1):
        comparison = exchange(k)
        for q, angle in (("X", 0), ("Y", math.pi/2)):
            # The quadrature plate rotates the left marked rail relative to the blank.
            plate = np.kron(law.SECTORS[0] + np.exp(1j*angle)*law.SECTORS[1], np.eye(6))
            analyzer = plate @ comparison @ plate.conj().T
            for apparatus in ("coherent", "sharp"):
                rows = []
                for sign in (1, -1):
                    project = (I + sign*SWAP)/2
                    branch = unitary @ project @ rho @ project @ unitary.conj().T
                    blocks = [branch]
                    if apparatus == "sharp":
                        blocks = []
                        for tags in ((1, 0), (0, 1)):
                            projector = np.zeros((36, 36))
                            projector[IDX[tags], IDX[tags]] = 1
                            blocks.append(projector @ branch @ projector)
                        # Check entire unnormalized output maps of the registered instrument.
                        for op, cut in zip(law.pair_kraus(operators), ((0, 0), (0, 1), (1, 0), (1, 1))):
                            x = op @ project @ rho @ project @ op.conj().T
                            expected = blocks[((1, 0), (0, 1)).index(cut)] if cut in ((1, 0), (0, 1)) else 0
                            worst = max(worst, float(np.max(abs(x-expected))))
                    for part in blocks:
                        weight = np.trace(part).real
                        contrast = np.trace(analyzer @ part).real
                        rows.extend([(weight + contrast)/2, (weight - contrast)/2])
                outputs[f"{apparatus}/{k}/{q}"] = rows
    assert worst < 2e-12
    return outputs, worst


def acquire():
    source = json.loads(STOCK.read_bytes())
    distances = json.loads(SCREENING.read_bytes())["pins_by_distance"]
    board = geometry(0)
    report = {"input_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in (STOCK, SCREENING)},
              "shots_per_setting": SHOTS, "signed_radius": EPS, "stations": {}}
    for n, lab_id in enumerate(contacts.LABS):
        lab = source["stations"][str(lab_id)]
        posted, pin, blank, turn = stock_source(lab["writer"])
        rng = np.random.default_rng(228101 + 30*n)
        stats = {}
        maxerr = 0.
        vacancy_counts = lab["writer"]["tracial_runs"][0]["minus"]
        vacancy_post = math.sqrt(2*(2*vacancy_counts[2]-sum(vacancy_counts[:2])) / contacts.PILOTS)
        for role, rho, setting in (("enrolled_pin", pin, posted),
                                   ("tracial_routing_vacancy", contacts.I3/3, vacancy_post)):
            cache = []
            for reverse in (False, True):
                tables, error = contact_banks(rho, blank, setting, reverse)
                maxerr = max(maxerr, error)
                cache.append(tables)
            placements = {}
            for d, ends in distances.items():
                assert ends == lab["boards"]["20"]["held_work"]["distances"][d]["pins"]
                for i, site in enumerate(ends):
                    # Extracting to ordered local bench (2,3) and restoring the residents.
                    gateway = tuple(sorted(board["gateway"][site].values()))
                    cell = Cell(gateway, True)
                    cell.visit(gateway[0])
                    placements[f"{d}/{i}"] = {setting: contacts.outcomes(rng, SHOTS, row)
                                                for setting, row in cache[i].items()}
            stats[role] = placements
        # Direct controlled return of the six native turns on the charged triplet.
        pulses = {}
        for power in (1, 2, 3):
            op = np.linalg.matrix_power(turn, 6 * power)
            actual = np.trace(pin @ op)
            cases = {"native": actual, "installed_plus": Z**power, "installed_minus": Z**(-power)}
            pulses[power] = {"quadratures": {name: [contacts.emitted(rng, (1+x)/2, SHOTS)
                                                     for x in (z.real, z.imag)]
                                             for name, z in cases.items()},
                             "native_return": [actual.real, actual.imag],
                             "distance_from_plus_centre": float(np.linalg.norm(op - Z**power*contacts.I3)),
                             "distance_from_minus_centre": float(np.linalg.norm(op - Z**(-power)*contacts.I3))}
        report["stations"][lab_id] = {"posted_contrast": posted, "vacancy_posted_contrast": vacancy_post, "pin_cells": distances, "local_seam": contacts.EDGE,
                                      "source_map_error": maxerr, "twist_records": stats, "native_and_controls": pulses,
                                      "fusion_odd_even": lab["hardware"]["one_two_three_like_charge_final_minus_plus"]}
    return report


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    output = json.dumps(acquire(), indent=1, default=float) + "\n"
    path = HERE / "records.json"
    if args.write:
        path.write_text(output)
    elif path.read_text() != output:
        raise SystemExit("Endpoint record replay differs")


if __name__ == "__main__":
    main()

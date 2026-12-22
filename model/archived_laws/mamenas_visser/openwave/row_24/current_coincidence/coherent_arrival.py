"""Calculate one-mark arrival and orbital-line records on a retained face."""
import argparse
import gzip
from hashlib import sha256
from itertools import product
import json

import numpy as np

from .formed_target import FORMATION, recovered, sphere
from .measure import HERE, SIGNS, law, references

PORTS = (5, 1, 0)
PAIRS = ((0, 1), (1, 2), (0, 2))
WORDS = tuple(product(SIGNS, repeat=3))
ARMS = ("coherent", "flag_before_final", "flag_each_contact", "posted_service")
SECTORS = (slice(0, 3), slice(3, 6))


def locate(wave, port):
    """Extract the block for a terminal sector read with one mark at port."""
    index = [SECTORS[0]] * 3
    index[port] = SECTORS[1]
    return wave[tuple(index)]


def flag(waves):
    """Copy the one-mark location into a distinct record for each block."""
    for wave in waves:
        for port in range(3):
            recorded = np.zeros_like(wave)
            locate(recorded, port)[:] = locate(wave, port)
            yield recorded


def turn(wave, pair, matrix):
    for port in pair:
        wave = np.moveaxis(np.tensordot(matrix, wave, axes=(1, port)), 0, port)
    return wave


def read(waves, basis):
    counts = np.zeros((3, 3))
    for wave in waves:
        for port in range(3):
            mark = np.moveaxis(locate(wave, port), port, 0).reshape(3, 9)
            counts[port] += (abs(basis.conj().T @ mark)**2).sum(axis=1)
    return counts


def run_word(start, word, turns, arm):
    waves = [start]
    for tick, (sign, pair) in enumerate(zip(word, PAIRS, strict=True)):
        if tick == 2 and arm == "flag_before_final":
            waves = list(flag(waves))
        matrix = turns[tick, sign]
        if arm == "posted_service":
            # Conditional on the posted setting. Use no retained comparison on
            # the delivered stocks. The caller accounts for the setting cohort.
            waves = [turn(wave, pair, matrix) for wave in flag(waves)]
        else:
            waves = [turn((wave + sign * wave.swapaxes(*pair)) / 2, pair, matrix)
                     for wave in waves]
            if arm == "flag_each_contact":
                waves = list(flag(waves))
    return waves


def paths(stocks, word, turns, arm):
    """Independent product-path expansion without the three-port tensor gates."""
    groups = {}
    for swaps in product((0, 1), repeat=3):
        places = list(stocks)
        mark = 0
        coefficient = 1 / 8
        records = []
        for tick, ((a, b), sign, swap) in enumerate(zip(PAIRS, word, swaps, strict=True)):
            if tick == 2 and arm == "flag_before_final":
                records.append(mark)
            if swap:
                places[a], places[b] = places[b], places[a]
                mark = b if mark == a else a if mark == b else mark
                coefficient *= sign
            for p in (a, b):
                places[p] = turns[tick, sign] @ places[p]
            if arm == "flag_each_contact":
                records.append(mark)
        key = (tuple(records), mark)
        wave = coefficient * np.einsum("a,b,c->abc", *places)
        groups[key] = groups.get(key, 0) + wave
    return groups.values()


def run():
    archive = (sphere.HERE / "formation.json.gz").read_bytes()
    assert sha256(archive).hexdigest() == FORMATION
    turns = {}
    eye = np.eye(6)
    for tick, pair in enumerate(PAIRS):
        edge = tuple(PORTS[port] for port in pair)
        for sign in SIGNS:
            blocks = law.seam_kraus(edge, np.sqrt(2) if sign < 0 else 0)
            matrix = sum(blocks)
            np.testing.assert_allclose(matrix.conj().T @ matrix, eye, atol=1e-12)
            for sector, block in zip(law.SECTORS, blocks, strict=True):
                np.testing.assert_allclose(sector @ matrix, block, atol=1e-12)
            turns[tick, sign] = matrix

    (neutral, _), (charged, _) = references()[0]
    basis = charged[3:]
    rows = []
    for level, region in json.loads(gzip.decompress(archive))["levels"].items():
        for cell in region["cells"]:
            if sum(sphere.clock.rest.sphere.first_word(cell)) != 1:
                continue
            port, _, made = recovered(cell)
            outcomes = {}
            for mode, incident in (("axial", neutral[:, 1]), ("upper", neutral[:, 2])):
                stocks = (made[0], incident, neutral[:, 1])
                start = np.einsum("a,b,c->abc", *stocks)
                by_arm = {}
                for arm in ARMS:
                    table = np.array([read(run_word(start, word, turns, arm), basis)
                                      for word in WORDS])
                    if arm == "posted_service":
                        # Each word is tested as a separate, externally fixed booking.
                        np.testing.assert_allclose(table.sum(axis=(1, 2)), 1, atol=1e-12)
                        np.testing.assert_allclose(table[:, 1:], 0, atol=1e-12)
                    else:
                        reference = np.array([read(paths(stocks, word, turns, arm), basis)
                                              for word in WORDS])
                        np.testing.assert_allclose(table, reference, atol=1e-12, rtol=0)
                        np.testing.assert_allclose(table.sum(), 1, atol=1e-12)
                    by_arm[arm] = table.tolist()
                outcomes[mode] = by_arm
            rows.append({"origin": [level, cell["cell"], port], "outcomes": outcomes})
    assert len(rows) == 18
    return {"formation_sha256": FORMATION, "ports": PORTS, "words": WORDS,
            "line_order": ["lower", "axial", "upper"], "rows": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    record = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    receipt = HERE / "coherent_arrival.json"
    if parser.parse_args().write:
        receipt.write_text(record)
    elif record != receipt.read_text():
        raise SystemExit("Coherent arrival records differ")

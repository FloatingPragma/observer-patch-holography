"""Join the actual neutral emitter to the retained three-contact charge census."""

import gzip
import json
from itertools import product
from pathlib import Path

import numpy as np

from ...row_24.current_coincidence import coherent_arrival as bench
from ...row_24.current_coincidence.measure import actual_source
from ...row_24.current_coincidence.single_contact import receivers
from .records import counts, digest, radius

SHOTS = 2**22
SEEDS = (302401, 302403)
SINGLE_MARK = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
OTHER_WORDS = tuple(
    word for word in product((0, 1), repeat=3) if word not in SINGLE_MARK
)
RECORD_WORDS = np.array(
    [word for word in SINGLE_MARK for _ in range(3)] + list(OTHER_WORDS)
)


def record(waves, basis):
    """Read all terminal sector words, then read the orbital line of a single mark."""
    waves = tuple(waves)
    single = bench.read(waves, basis).ravel()
    complement = []
    for word in OTHER_WORDS:
        block = tuple(bench.SECTORS[sector] for sector in word)
        complement.append(sum(np.vdot(wave[block], wave[block]).real for wave in waves))
    return np.r_[single, complement]


def phase_extension(donors, neutral, source, turns):
    """Reuse the published phase witness with a fresh original-start emission bank."""
    origin = ["13", 1135, 10]
    donor = next(stock for key, stock in donors if key == origin)
    analyzer = tuple(receivers())[4]  # 12 Y in the published order.
    word = bench.WORDS.index((-1, -1, 1))
    outcome = 7  # Port 0 (third in the instrument), orbital outcome 1.
    shots = 2**27
    stations = []
    for seed in (302411, 302413):
        rng = np.random.default_rng(seed)
        rows = {}
        for arm in ("coherent", "flag_before_final"):
            by_source = {}
            for label, incident in (
                ("emitted", neutral[:, 2]),
                ("lower", neutral[:, 0]),
            ):
                stocks = (donor, incident, neutral[:, 1])
                start = np.einsum("a,b,c->abc", *stocks)
                law = np.array(
                    [
                        record(bench.run_word(start, signs, turns, arm), analyzer)
                        for signs in bench.WORDS
                    ]
                )
                reference = np.array(
                    [
                        record(bench.paths(stocks, signs, turns, arm), analyzer)
                        for signs in bench.WORDS
                    ]
                )
                np.testing.assert_allclose(law, reference, atol=1e-12, rtol=0)
                if label == "emitted":
                    source_tape = counts(rng, source, shots)
                    trials = source_tape[:, 1, 2]
                else:
                    source_tape = counts(
                        rng, [0.5, 0.5], shots
                    )  # Refusal, then admission.
                    trials = source_tape[1:]
                tape = np.array([counts(rng, law, int(n)) for n in trials])
                admitted = int(trials.sum())
                estimate = int(tape[:, word, outcome].sum()) / admitted
                assert abs(estimate - law[word, outcome]) < radius(admitted)
                by_source[label] = {
                    "source": source_tape.tolist(),
                    "counts": tape.tolist(),
                    "frequency": estimate,
                    "prediction": float(law[word, outcome]),
                    "radius": radius(admitted),
                }
            emitted, lower = by_source["emitted"], by_source["lower"]
            difference = emitted["frequency"] - lower["frequency"]
            error = emitted["radius"] + lower["radius"]
            expected = emitted["prediction"] - lower["prediction"]
            if arm == "coherent":
                assert difference > error and abs(expected - 0.0033026506981) < 1e-12
            else:
                assert abs(difference) < error and abs(expected) < 1e-12
            rows[arm] = {
                "banks": by_source,
                "difference_interval": [difference - error, difference + error],
            }
        stations.append({"seed": seed, "arms": rows})
    return {
        "design_sha256": digest(Path(__file__).with_name("PHASE_DESIGN.md")),
        "origin": origin,
        "shots": shots,
        "setting": "12 Y",
        "witness_contact_word": word,
        "witness_terminal_index": outcome,
        "stations": stations,
    }


def acquire():
    archive = bench.sphere.HERE / "formation.json.gz"
    assert digest(archive) == bench.FORMATION
    donors = []
    for level, region in json.loads(gzip.decompress(archive.read_bytes()))[
        "levels"
    ].items():
        for cell in region["cells"]:
            if sum(bench.sphere.clock.rest.sphere.first_word(cell)) == 1:
                port, _, stocks = bench.recovered(cell)
                donors.append(([level, cell["cell"], port], stocks[0]))
    assert len(donors) == 18

    (neutral, _), (charged, _) = bench.references()[0]
    _, accepted, emitted, source = actual_source("emitted")
    np.testing.assert_allclose(
        emitted, np.outer(neutral[:, 2], neutral[:, 2].conj()), atol=2e-13, rtol=0
    )
    np.testing.assert_allclose(accepted, source[:, 1, 2], atol=2e-13)
    turns = {}
    for tick, pair in enumerate(bench.PAIRS):
        edge = tuple(bench.PORTS[port] for port in pair)
        for sign in bench.SIGNS:
            turns[tick, sign] = sum(
                bench.law.seam_kraus(edge, np.sqrt(2) if sign < 0 else 0)
            )
    stations = [{"seed": seed, "cells": []} for seed in SEEDS]
    generators = [np.random.default_rng(s) for s in SEEDS]
    for origin, donor in donors:
        outputs = {}
        for name, incident in (
            ("emitted", neutral[:, 2]),
            ("axial", neutral[:, 1]),
            ("opposite_circular", neutral[:, 0]),
        ):
            stocks = (donor, incident, neutral[:, 1])
            start = np.einsum("a,b,c->abc", *stocks)
            outputs[name] = {}
            for arm in bench.ARMS:
                table = np.array(
                    [
                        record(bench.run_word(start, word, turns, arm), charged[3:])
                        for word in bench.WORDS
                    ]
                )
                if arm == "posted_service":
                    # Each word is an independently fixed intervention, not a sampled comparison sign.
                    np.testing.assert_allclose(table.sum(axis=1), 1, atol=1e-12)
                    np.testing.assert_allclose(table[:, 3:], 0, atol=2e-13)
                else:
                    alternative = np.array(
                        [
                            record(bench.paths(stocks, word, turns, arm), charged[3:])
                            for word in bench.WORDS
                        ]
                    )
                    np.testing.assert_allclose(table, alternative, atol=1e-12, rtol=0)
                    np.testing.assert_allclose(table.sum(), 1, atol=1e-12)
                outputs[name][arm] = table
        for mode, expected in (
            ("emitted", 1 / 32),
            ("axial", 1 / 16),
            ("opposite_circular", 1 / 32),
        ):
            free = outputs[mode]["coherent"]
            flagged = outputs[mode]["flag_before_final"]
            np.testing.assert_allclose(
                free[0, 6:9].sum() - flagged[0, 6:9].sum(), expected, atol=1e-12
            )
            np.testing.assert_allclose(
                [free[:, 6:9].sum(), flagged[:, 6:9].sum()], 3 / 8, atol=1e-12
            )
        words = np.unique(RECORD_WORDS, axis=0)
        census = (RECORD_WORDS[:, None] == words[None, :]).all(axis=2)
        for arm in bench.ARMS:
            np.testing.assert_allclose(
                outputs["emitted"][arm] @ census,
                outputs["opposite_circular"][arm] @ census,
                atol=1e-12,
            )
        for rng, station in zip(generators, stations, strict=True):
            row = {"origin": origin, "arms": {}}
            for mode, arms in outputs.items():
                row["arms"][mode] = {}
                for arm, p in arms.items():
                    if arm == "posted_service":
                        if mode == "emitted":
                            sources = [counts(rng, source, SHOTS) for _ in p]
                            data = np.array(
                                [
                                    [
                                        counts(rng, detector, int(n))
                                        for n in tape[:, 1, 2]
                                    ]
                                    for detector, tape in zip(p, sources, strict=True)
                                ]
                            )
                            row["arms"][mode][arm] = {
                                "by_posted_word": data.tolist(),
                                "source_by_posted_word": [s.tolist() for s in sources],
                            }
                        else:
                            data = np.array(
                                [counts(rng, detector, SHOTS) for detector in p]
                            )
                            row["arms"][mode][arm] = {"by_posted_word": data.tolist()}
                        assert not data[..., 3:].any()
                        continue
                    if mode == "emitted":
                        source_read = counts(rng, source, SHOTS)
                        trials = source_read[:, 1, 2]
                        bank = np.array([counts(rng, p, int(n)) for n in trials])
                        row["arms"][mode][arm] = {
                            "source": source_read.tolist(),
                            "counts": bank.tolist(),
                        }
                    else:
                        bank = counts(rng, p, SHOTS)[None]
                        row["arms"][mode][arm] = {"counts": bank.tolist()}
                    aggregate = bank.sum(axis=0)
                    n = int(aggregate.sum())
                    assert n > 0
                    # Decode by terminal location, without using the source orbital or sign.
                    source_loss = n - int((aggregate @ RECORD_WORDS[:, 0]).sum())
                    receiver_gain = int(
                        (aggregate @ RECORD_WORDS[:, 1:].sum(axis=1)).sum()
                    )
                    assert source_loss == receiver_gain and not aggregate[:, 9:].any()
                    assert np.max(abs(aggregate / n - p)) <= radius(n)
                    row["arms"][mode][arm]["charge_loss"] = source_loss
                    row["arms"][mode][arm]["charge_gain"] = receiver_gain
            station["cells"].append(row)
    return {
        "formation_sha256": bench.FORMATION,
        "shots": SHOTS,
        "ports": bench.PORTS,
        "contact_words": bench.WORDS,
        "terminal_sector_words": RECORD_WORDS.tolist(),
        "orbital_line_order": ["lower", "axial", "upper"],
        "stations": stations,
        "phase_extension": phase_extension(donors, neutral, source, turns),
    }

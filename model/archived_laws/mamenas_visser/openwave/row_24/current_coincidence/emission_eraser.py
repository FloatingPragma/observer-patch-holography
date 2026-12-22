"""Read an emitted phase on the arriving mark with delayed route readout."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...row_09.current_attachment.__main__ import branches
from ...row_22.source_orientation.measure import PLANES, receiver
from . import coherent_arrival as route
from . import held_release as held
from .measure import bank


RECEIPT = Path(__file__).with_name("emission-eraser.json.gz")
SEEDS = (241307, 241321)
STARTS = 2**34
FAMILY = 2**16
EPS = 2 * sqrt(log(2 * FAMILY / 0.01) / (2 * STARTS))
TOL = 2e-12
TARGET = 2
WORD = route.WORDS.index((-1, -1, -1))


def advance(wave, pair, sign, turn):
    return route.turn((wave + sign * wave.swapaxes(*pair)) / 2, pair, turn)


def arrival_blocks(stocks, turns):
    start = np.einsum("i,j,k->ijk", *stocks)
    runs = {arm: [] for arm in ("no_pointer", "read_route", "erase_route")}
    root = np.exp(2j * np.pi / 3)
    for word in route.WORDS:
        approaching = start
        for i in range(2):
            approaching = advance(
                approaching, route.PAIRS[i], word[i], turns[i, word[i]]
            )
        incoming = tuple(route.flag((approaching,)))
        after = [
            advance(part, route.PAIRS[2], word[2], turns[2, word[2]])
            for part in incoming
        ]
        uninterrupted = sum(after)
        pooled = route.run_word(start, word, turns, "coherent")[0]
        np.testing.assert_allclose(uninterrupted, pooled, atol=TOL, rtol=0)
        np.testing.assert_allclose(
            after,
            route.run_word(start, word, turns, "flag_before_final"),
            atol=TOL,
            rtol=0,
        )
        runs["no_pointer"].append([uninterrupted])
        runs["read_route"].append(after)
        runs["erase_route"].append(
            [
                sum(root ** (-k * p) * wave for p, wave in enumerate(after))
                / np.sqrt(3)
                for k in range(3)
            ]
        )

    # A fresh address calibration on the registered product turns keeps
    # the archived mark at its own input port on every posted word.
    for word in route.WORDS:
        for posted in route.run_word(start, word, turns, "posted_service"):
            assert max(np.linalg.norm(route.locate(posted, p)) for p in (1, 2)) < TOL

    return {
        arm: np.array(
            [
                [
                    [
                        np.moveaxis(route.locate(wave, p), p, 0).reshape(3, 9)
                        for p in range(3)
                    ]
                    for wave in pointer
                ]
                for pointer in words
            ]
        )
        for arm, words in runs.items()
    }


def readouts(blocks):
    # Read three mutually calibrated signed circular planes on fresh banks.
    laws = []
    for plane in PLANES:
        frame = receiver(*plane)[1]["circular"]
        laws.append(
            {
                arm: (abs(np.einsum("qi,...ij->...qj", frame.conj(), wave)) ** 2).sum(
                    axis=-1
                )
                for arm, wave in blocks.items()
            }
        )
    for law in laws:
        for p in law.values():
            assert abs(p.sum() - 1) < TOL
        np.testing.assert_allclose(
            law["erase_route"][:, 0], law["no_pointer"][:, 0] / 3, atol=TOL, rtol=0
        )
        np.testing.assert_allclose(
            law["erase_route"].sum(axis=1),
            law["read_route"].sum(axis=1),
            atol=TOL,
            rtol=0,
        )
        np.testing.assert_allclose(
            law["read_route"][..., 0], law["read_route"][..., 1], atol=TOL, rtol=0
        )
    return laws


def read_events(table):
    arrivals = table[..., TARGET, :].sum(axis=-1)
    mark = table[WORD, 0, TARGET]
    return {
        "arrival_all_words_and_pointer_reads": int(arrivals.sum()),
        "arrival_all_plus": int(arrivals[0].sum()),
        "arrival_all_plus_pointer_zero": int(arrivals[0, 0]),
        "matched_word_pointer_zero_mark_plus_minus": int(mark[0]) - int(mark[1]),
        "matched_word_pointer_zero_arrival": int(mark.sum()),
    }


def run(center, topology):
    end = held.law
    turns = {
        (k, s): sum(
            end.seam_kraus(
                tuple(route.PORTS[p] for p in edge), 0 if s == 1 else np.sqrt(2)
            )
        )
        for (k, edge), s in product(enumerate(route.PAIRS), route.SIGNS)
    }
    # The conjugated release uses the conjugate of the calibrated emitted
    # line and the corresponding conjugate monochromator on the real source.
    assert all(np.max(abs(op.imag)) < TOL for word in branches() for op in word)
    neutral, _, calibration = held.source_laws()
    candidates = list(held.level13()) + list(held.level202(center, topology))
    specs = {
        "upper": calibration["emitted"],
        "lower_conjugate": calibration["emitted"],
        "axial": calibration["host"],
    }
    rows = []
    for origin, marked in candidates:
        assert np.max(abs(np.outer(marked, marked.conj()).imag)) < TOL
        inputs = {
            key: (tag, ray.conj() if key == "lower_conjugate" else ray, event_law)
            for key, (tag, ray, event_law, _) in specs.items()
        }
        expected = {
            code: readouts(arrival_blocks((marked, ray, neutral[:, 1]), turns))
            for code, (_, ray, _) in inputs.items()
        }
        maximum = 0.0
        for a, b, c in zip(
            expected["upper"],
            expected["lower_conjugate"],
            expected["axial"],
            strict=True,
        ):
            for name in a:
                reflected = a[name][:, [0, 2, 1]] if name == "erase_route" else a[name]
                np.testing.assert_allclose(
                    reflected[..., [1, 0, 2]], b[name], atol=TOL, rtol=0
                )
                if name == "erase_route":
                    np.testing.assert_allclose(
                        c[name][..., 0],
                        c[name].take([0, 2, 1], axis=1)[..., 1],
                        atol=TOL,
                        rtol=0,
                    )
                else:
                    np.testing.assert_allclose(
                        c[name][..., 0], c[name][..., 1], atol=TOL, rtol=0
                    )
            isolated = a["no_pointer"][WORD, 0, TARGET]
            maximum = max(maximum, abs(isolated[0] - isolated[1]) / 2)
        stations = []
        for seed in SEEDS:
            rng = np.random.default_rng(
                [
                    seed,
                    origin["level"],
                    origin.get("sweep", int(origin["owner"]) % 2**32),
                ]
            )
            sampled = {}
            for name, (tag, _, source_law) in inputs.items():
                phases = []
                for measurement in expected[name]:
                    records = {}
                    for arm, law in measurement.items():
                        # Separate source and receiver banks with joint sign
                        # bookkeeping and the original starts as denominator.
                        source_counts = bank(rng, source_law, STARTS)
                        admitted = source_counts[:, 1, tag]
                        if name == "axial":
                            admitted = rng.binomial(admitted, 0.5)
                        captured = [bank(rng, law, int(n)) for n in admitted]
                        events = read_events(np.sum(captured, axis=0))
                        arrival_law = law[..., TARGET, :].sum(axis=-1)
                        for label, prob in (
                            ("arrival_all_words_and_pointer_reads", arrival_law.sum()),
                            ("arrival_all_plus", arrival_law[0].sum()),
                            ("arrival_all_plus_pointer_zero", arrival_law[0, 0]),
                        ):
                            aim = 0.5 * prob
                            assert abs(events[label] / STARTS - aim) < EPS
                        mark = law[WORD, 0, TARGET]
                        aim = 0.5 * (mark[0] - mark[1])
                        assert (
                            abs(
                                events["matched_word_pointer_zero_mark_plus_minus"]
                                / STARTS
                                - aim
                            )
                            < EPS
                        )
                        records[arm] = {
                            "source_banks": source_counts.tolist(),
                            "admitted_by_source_sign": admitted.tolist(),
                            "terminal_banks": [c.tolist() for c in captured],
                            "events": events,
                        }
                    phases.append(records)
                sampled[name] = phases
            stations.append(sampled)
        rows.append(
            {
                "origin": origin,
                "largest_absolute_forecast_signed_phase_per_start": float(maximum),
                "stations": stations,
            }
        )
    assert all(
        any(
            row["origin"]["level"] == level
            and row["largest_absolute_forecast_signed_phase_per_start"] > EPS
            for row in rows
        )
        for level in (13, 202)
    )
    return {
        "long_center_file_sha256": sha256(center.read_bytes()).hexdigest(),
        "starts_per_bank": STARTS,
        "simultaneous_99pct_signed_mean_allowance": EPS,
        "seeds": SEEDS,
        "terminal_axes": ["sign_word", "pointer", "mark_address", "circular_line"],
        "planes": PLANES,
        "marked_phase_word": route.WORDS[WORD],
        "rows": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("center", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    output = (
        json.dumps(run(opts.center, opts.topology), separators=(",", ":")) + "\n"
    ).encode()
    if opts.write:
        RECEIPT.write_bytes(gzip.compress(output, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != output:
        raise ValueError("Emission and route erasure counts differ from the receipt")
    print(
        "Verified signed marked phase and delayed routing records on the held archive."
    )

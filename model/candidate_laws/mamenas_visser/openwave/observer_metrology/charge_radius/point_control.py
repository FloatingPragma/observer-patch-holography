"""Co-oriented two-probe test of a point charge and a two-mark face."""

from hashlib import sha256
from pathlib import Path

import numpy as np

from .instrument import apparatus, intensities, SHOTS

SEEDS = (596461, 179987)


def probabilities(a):
    p = abs(a) ** 2
    mean = float(p.mean())
    together = float(np.mean(p**2))
    result = {"bypass": intensities(a)}
    for key, both in (("attached", together), ("scrambled", mean * mean)):
        result[key] = [both, mean - both, mean - both, 1 - 2 * mean + both]
    return result


def experiment(records):
    vertices, directions = apparatus()
    rngs = [np.random.default_rng(s) for s in SEEDS]
    data = []
    for row in records["cells"]:
        face = row["faces"]["proton"]
        item = {k: row[k] for k in ("level", "root", "cell")}
        if "reason" in face:
            item["reason"] = face["reason"]
        else:
            positions = vertices[face["ports"]]
            chart = directions @ (positions - positions.mean(axis=0)).T
            gains = np.asarray(face["marks"]) - 1 / 3
            item["banks"] = {}
            for label, k in (("sqrt2", np.sqrt(2)), ("3", 3.0)):
                phase = np.exp(1j * k * chart)
                amplitudes = {
                    "face": phase @ gains / 3,
                    "displaced_point": phase[:, 0] / 3,
                    "central_point": np.full(len(phase), 1 / 3),
                }
                settings = {}
                for kind, a in amplitudes.items():
                    output = probabilities(a)
                    settings[kind] = [
                        {
                            name: rng.multinomial(
                                SHOTS, np.maximum(p, 0) / sum(np.maximum(p, 0))
                            ).tolist()
                            for name, p in output.items()
                        }
                        for rng in rngs
                    ]
                item["banks"][label] = settings
        data.append(item)
    return {
        "seeds": list(SEEDS),
        "protocol_sha256": sha256(
            Path(__file__).with_name("POINT_PROTOCOL.md").read_bytes()
        ).hexdigest(),
        "cells": data,
    }


def reduce_banks(samples, allowance, band, signed):
    result = {}
    for level in (12, 13):
        enrolled = [
            c["banks"] for c in samples["cells"] if c["level"] == level and "banks" in c
        ]
        level_data = {}
        for k in ("sqrt2", "3"):
            data = {}
            for kind in ("face", "displaced_point", "central_point"):
                readings = []
                for lab in (0, 1):
                    banks = [s[k][kind][lab] for s in enrolled]
                    totals = {
                        word: np.sum([b[word] for b in banks], axis=0)
                        for word in banks[0]
                    }
                    n = int(totals["bypass"].sum())
                    common = totals["attached"]
                    direct = float((common[0] + common[1]) / n)
                    double = float(common[0] / n)
                    baseline = float(totals["scrambled"][0] / n)
                    unit_error = allowance(n, 1)
                    readings.append(
                        {
                            "cells": len(enrolled),
                            "starts_per_bank": n,
                            "amplitude": band(
                                signed(totals["bypass"], 3), allowance(n, 6)
                            ),
                            "single_click": band(direct, unit_error),
                            "double_click": band(double, unit_error),
                            "scrambled_double": band(baseline, unit_error),
                            "excess": band(double - baseline, 2 * unit_error),
                        }
                    )
                data[kind] = readings
            level_data[k] = data
        result[str(level)] = level_data
    return result

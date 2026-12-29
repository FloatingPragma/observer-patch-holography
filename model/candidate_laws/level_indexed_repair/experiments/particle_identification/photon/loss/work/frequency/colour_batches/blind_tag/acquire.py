"""Apply one source-blind bank of fixed spectral filters to the actual upstream fields."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch
import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[7]
PULSED = LAW / "openwave/chamber/line_weights/pulsed"
SOURCE = run_path(str(PULSED / "acquire.py"))
READ = run_path(str(PULSED / "read.py"))
GAIN = 2**23 - 1


def power(fields):
    return sum(float(np.vdot(y, y).real) for y in fields.values())


def scale(fields, factor):
    return {ell: y * factor for ell, y in fields.items()}


def normalized(fields):
    return scale(fields, 1 / np.sqrt(power(fields)))


def actual_outputs():
    # The original encoder and all its outputs run unchanged. Retain the very
    # input arrays that produced each codeword, in the privately loaded source module.
    inputs = {}

    def record(fields, shape, *args, **kwargs):
        words = SOURCE["encode"](fields, shape, *args, **kwargs)
        inputs[id(words)] = {ell: y.copy() for ell, y in fields.items()}
        return words

    original = SOURCE["exposures"]
    with patch.dict(original.__globals__, {"encode": record}):
        arms = original()
    prior = READ["open_books"]("books.json.gz")
    for level in ("4", "202"):
        assert set(arms) == set(prior[level])
        for arm, words in arms.items():
            assert len(words) == 15
            for book in prior[level][arm]["books"].values():
                assert READ["PREVIOUS"]["decode"](book) == words
    return {arm: inputs[id(words)] for arm, words in arms.items()}


def commission(reference):
    radius, p, off = SOURCE["original_radial"]()
    shape = run_path(str(PULSED.parents[1] / "bands.py"))["unit_potential"](
        np.arange(1, len(radius) + 1))
    applied = p * reference
    applied[1:] += off * reference[:-1]
    applied[:-1] += off * reference[1:]
    baseline = np.vdot(reference, applied).real
    red = SOURCE["OPTICAL"]["red_frequency"](SOURCE["OPTICAL"]["books"]()["fillable"])
    offsets = [float(F(4, 3) * red * ratio) for ratio in (1, F(27, 20))]
    half_gap = (offsets[1] - offsets[0]) / 2
    bound = (1 + (half_gap / SOURCE["GAMMA"])**2)**(-SOURCE["ORDER"])
    diagonals = {ell: p + (ell * (ell + 1) / 2 - 1) / radius**2 for ell in (0, 2)}

    def read_field(fields):
        # No donor name, frequency, source strength, timing, or switch enters.
        assert fields.keys() <= diagonals.keys()
        projected, spatial = [], []
        for offset in offsets:
            filtered = {ell: SOURCE["pump"](diagonals[ell], off, y, baseline + offset)
                        for ell, y in fields.items()}
            accepted = scale(filtered, 1 / np.sqrt(1 + bound))
            projected.append(power(accepted))
            codes = SOURCE["encode"](accepted, shape)
            assert codes[0] == round(GAIN * projected[-1])
            spatial.extend(codes[1:3])
        incoming = power(fields)
        residual = incoming - sum(projected)
        assert min(incoming, *projected, residual) >= -1e-12
        return [round(GAIN * w) for w in (incoming, *projected, residual)] + spatial

    return read_field


def preparations(outputs):
    states = {label: normalized(outputs[label])
              for label in ("red", "higher", "level 5", "level 6", "higher d reversed")}
    states["blank"] = outputs["pump off"]
    states["raw red"] = outputs["red"]
    states["raw higher"] = outputs["higher"]
    for arm in ("red", "higher"):
        states["quarter " + arm] = scale(states[arm], 0.5)
    # Exchanged held input amplitudes, with a second relative phase as a
    # control. The receiver is unchanged and receives only the combined field.
    for label, a, b in (("balanced", 1, 1), ("balanced reversed", 1, -1),
                        ("red-rich", 2, 1), ("higher-rich", 1, 2)):
        states[label] = normalized({ell: a * states["red"][ell] + b * states["higher"][ell]
                                    for ell in (0, 2)})
    return states


def acquire():
    outputs = actual_outputs()
    receiver = commission(outputs["p reference"][1])
    codes = {name: receiver(fields) for name, fields in preparations(outputs).items()}
    earlier = json.loads((PULSED.parents[1] / "books.json").read_bytes())["arms"]
    data = {}
    for level in (4, 202):
        (commissioned,) = [r["books"] for r in earlier
                           if r["level"] == level and r["label"] == "original"]
        data[str(level)] = {arm: SOURCE["capture"](level, words, commissioned)
                            for arm, words in codes.items()}
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw

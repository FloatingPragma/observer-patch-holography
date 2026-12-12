"""Retrospective one-appointment bound at fixed oscillator response."""

from argparse import ArgumentParser
from hashlib import sha256
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ERROR = 1e-8


def interval(pair):
    p, q = map(float, pair)
    visibility = math.hypot(2 * p - 1, 2 * q - 1)
    # Joint component error at most 2 sqrt(2) * ERROR. Round to 3
    # to include decimal input and double arithmetic.
    if not 3 * ERROR < visibility <= 1 + 3 * ERROR:
        raise ValueError("visibility outside calibrated range")
    return (-math.log(visibility + 3 * ERROR), -math.log(visibility - 3 * ERROR))


def bound(ground, thermal):
    return 0.6 * interval(ground)[0] + 0.4 * interval(thermal)[0]


def compare():
    raw = (HERE / "readings.json").read_bytes()
    data = json.loads(raw)
    beta = float(data["beta_control"])
    if not 0 < beta <= 21 or beta / 21 * math.exp(-(21 - beta) * math.pi / 3) <= 0.4:
        raise ValueError("invalid comparison rate")
    result = {
        "readings_sha256": sha256(raw).hexdigest(),
        "error_per_probability": ERROR,
        "pairs": [],
    }
    for row in data["pairs"]:
        a, b = (row[k]["hit_probabilities"]["00"][1] for k in ("registered", "thermal"))
        limit = bound(a, b)
        if limit > interval(b)[1]:
            raise ValueError("false thermal rejection")
        result["pairs"].append(
            dict(
                owners=row["owners"],
                upper_registered=interval(a)[1],
                lower_thermal=limit,
                gap=limit - interval(a)[1],
            )
        )
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = compare()
    dst = HERE / "first.json"
    if parser.parse_args().write:
        with dst.open("x") as f:
            json.dump(result, f, indent=2)
            f.write("\n")
    else:
        saved = json.loads(dst.read_text())
        for a, b in zip(result["pairs"], saved["pairs"], strict=True):
            for k in ("upper_registered", "lower_thermal", "gap"):
                if abs(a[k] - b[k]) > 1e-14:
                    raise ValueError("changed measurement")
                a[k] = b[k]
        if result != saved:
            raise ValueError("changed source")
    print(result)

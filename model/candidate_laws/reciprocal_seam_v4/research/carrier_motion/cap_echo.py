"""Forecast echoes conditional on a cap reader also measuring a clock rate."""

import argparse
import hashlib
import json
from math import acosh, atanh, cos, cosh, sqrt
from pathlib import Path

from .registration import HERE

SOURCE = "88b3b6be2f45da9d47ba1da32ea463b58842c6e25660767b83036ea71508b6d4"
FILE = HERE / "cap_clock.json"
FIELDS = (
    "centre",
    "share_nominal",
    "share",
    "edge_angle",
    "q_sky",
    "q_local",
    "q_predicted",
    "q_from_share",
    "unresolved_share",
    "resolved",
)


def extract(path):
    raw = path.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == SOURCE
    clock = json.loads(raw)["charts"]["L4_full"]["clock"]
    rows = [dict(zip(clock["columns"], row, strict=True)) for row in clock["rows"]]
    return {"source": SOURCE, "rows": [{key: r[key] for key in FIELDS} for r in rows]}


def echo(x, a=0.0):
    """Central two-way time divided by R/c for an areal radius x times R."""
    assert 0 <= x < 1 and a > -1
    t = atanh(x)
    return 2 * (t + a * (t - x))


def bearing(q, p, local_round_trip):
    """Emitter has rate q. Use its own corrected round trip in units R/c."""
    assert 0 < q < 1 and 0 < p < 1
    return (1 - q * p * cosh(local_round_trip / (2 * q))) / sqrt(
        (1 - q * q) * (1 - p * p)
    )


def report():
    raw = FILE.read_bytes()
    rows = json.loads(raw)
    assert rows["source"] == SOURCE
    predictions = []
    for r in rows["rows"]:
        assert abs(cos(r["edge_angle"] / 2) - r["q_predicted"]) < 1e-9
        assert abs(sqrt(1 - r["share"]) - r["q_from_share"]) < 1e-9
        assert r["resolved"] == (r["unresolved_share"] < 1e-3)
        if not r["resolved"]:
            continue
        x = sqrt(r["share"])
        predictions.append(
            {
                "station": r["centre"],
                "share_nominal": r["share_nominal"],
                "radius_from_share": x,
                "radius_from_q_sky": sqrt(1 - r["q_sky"] ** 2),
                "echo_from_q_sky": 2 * acosh(1 / r["q_sky"]),
                "echo_from_q_local": 2 * acosh(1 / r["q_local"]),
                "echo_from_share": echo(x),
                "rival_from_share": echo(x, 1),
                "measured_echo": None,
            }
        )
    assert len(predictions) == 12 and len(rows["rows"]) == 18
    return {
        "source_sha256": SOURCE,
        "extract_sha256": hashlib.sha256(raw).hexdigest(),
        "chart": "L4_full",
        "predictions": predictions,
        "half_screen": [echo(sqrt(0.5), a) for a in (0, 1)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-source", type=Path)
    args = parser.parse_args()
    if args.verify_source:
        assert extract(args.verify_source) == json.loads(FILE.read_bytes())
    print(json.dumps(report(), indent=2))

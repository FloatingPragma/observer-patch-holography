"""Direct polar admission on the one-exposure angular relay."""

import argparse
import json
from hashlib import sha256
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..scatter import redistribution
from ..skywalk import gain
from . import experiment, filtered, pairs, panel

HERE = Path(__file__).parent
N = 1 << 34
SEED = 202612171436
TILT = 1 / 8


def arrivals(f):
    v, w, _ = panel.design()
    hidden = pairs.latent(panel.settings()[0], False)[1]
    crossed = filtered.tickets(f, v)
    # Active probability derivative per unit controller strength before correction.
    return round(
        float(
            2 * crossed @ np.array(hidden[:, 0] - hidden[:, 1], float) / (w @ crossed)
        ),
        14,
    )


def polar(rng, p, d, clock):
    up, cost = gain.exit_law(d, p)
    gain.eq(up, p**d / (p**d + (1 - p) ** d))
    q = round(0.5 + clock * (up - 0.5), 14)
    rows = []
    for offset in (-TILT, TILT):
        weights = panel.sky.response(
            q, np.array([offset, 0, 0]), panel.sky.effects(False, "X")
        )
        gain.eq(weights, [q * (1 + offset) / 2, q * (1 - offset) / 2, 1 - q])
        rows.append(
            rng.multinomial(
                N, [q * (1 + offset) / 2, q * (1 - offset) / 2, 1 - q]
            ).tolist()
        )
    observed = 1 - sum(r[-1] for r in rows) / (2 * N)
    return {
        "signs_and_blanks": rows,
        "q": observed,
        "mean_cost": float(cost),
        "nominal": q,
    }


def contrast(rng, d, delta, clock):
    high, low = [polar(rng, 0.5 + z * delta / 4, d, clock) for z in [1, -1]]
    error = sqrt(26 / (4 * N))
    bounds = [
        9 * log((high["q"] + s * error) / (low["q"] - s * error)) for s in (-1, 0, 1)
    ]
    return {
        "high": high,
        "low": low,
        "read": bounds,
        "predicted": 9 * log(high["nominal"] / low["nominal"]),
    }


def sample(rng, f, bank, c, centre):
    delta = arrivals(f)
    clock = min(1.0, c["rate"] / centre["rate"])
    x = sqrt(1 - 1 / float(f.normal[0]) ** 2)
    s = sqrt(1 - x * x)
    predicted = 9 * delta
    full = contrast(rng, 4, delta, clock)
    price = bank["full"]["action"]
    return {
        "normal": bank["receiver"],
        "clock": clock,
        "lapse": s,
        "main": full,
        "first_present": contrast(rng, 1, delta, clock),
        "mixed": contrast(rng, 4, 0, clock),
        "walk": gain.walk(rng, 4, 0.5 + delta / 4),
        "from_action": 4 * clock * price / filtered.K,
        "tangent": 4 * s * predicted,
        "post_launch": 4 * s * bank["required_raw"] / filtered.K,
        "corrected": 4 * s * bank["required_corrected"] / filtered.K,
    }


def run():
    src = HERE / "filtered.json"
    bank = json.loads(src.read_text())
    assert bank["manifest"] == panel.sky.registration()["manifest"]
    rng = np.random.default_rng(SEED)
    normals = panel.settings()
    tapes = {}
    rows = []
    for f, b in zip(normals, bank["receipt"], strict=True):
        key = str(f.normal[0])
        if key not in tapes:
            x = sqrt(1 - 1 / float(f.normal[0]) ** 2)
            tapes[key] = redistribution.clock(rng, x, 0.5)
        rows.append(sample(rng, f, b, tapes[key], tapes["1"]))
    return experiment.rounded(
        {
            "seed": SEED,
            "manifest": bank["manifest"],
            "source_sha256": sha256(src.read_bytes()).hexdigest(),
            "N": N,
            "tilt": TILT,
            "renewal_samples": redistribution.N,
            "clocks": tapes,
            "rows": rows,
        }
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = run()
    dst = HERE / "local.json"
    if parser.parse_args().write:
        dst.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        experiment.replay(data, json.loads(dst.read_text()))
    for i in [0, 7, 10]:
        row = data["rows"][i]
        print(
            i,
            row["main"]["read"],
            row["tangent"],
            row["post_launch"],
            row["corrected"],
            row["first_present"]["read"],
            row["from_action"],
        )

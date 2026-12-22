"""Read independently sampled six-line entropy on each stock used by the full clock."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def collect():
    protocol = json.loads((HERE / "matched-material-protocol.json").read_bytes())
    assert (
        hashlib.sha256((HERE / "MATCHED_MATERIAL.md").read_bytes()).hexdigest()
        == protocol["design_sha256"]
    )
    clock = json.loads((HERE / "full-clock.json").read_bytes())
    n = protocol["shots"]
    radius = math.sqrt(math.log(2 * 32768 / 0.01) / (2 * n))
    rng = np.random.default_rng(protocol["seed"])
    rows = []
    for row in clock["panels"]:
        stocks = [row["belt"]] * 12
        stocks[0] = row["pole0"]
        stocks[3] = row["pole3"]
        material = []
        entropy = width = reference_score = 0.0
        for i, s in enumerate(stocks):
            p = np.array([s / 3] * 3 + [(1 - s) / 3] * 3)
            six = rng.multinomial(n, p)
            first = int(rng.binomial(n, s))
            q = six / n
            assert np.max(abs(p - q)) < radius and abs(first / n - s) < radius
            entropy -= sum(q * np.log(q))
            # For d=p-q, sum d=0 and positive d sums to at most 3r;
            # D(p||q) <= sum d_i^2 / q_i.
            width += 3 * radius * math.log(max(q) / min(q)) + 6 * radius**2 / min(q)
            if i in (0, 3):
                reference_score += math.log(3) * first / n
            material.append(dict(six=six.tolist(), first=first, second=n - first))
        rows.append(
            dict(
                name=row["name"],
                t=row["t"],
                banks=material,
                entropy=entropy,
                entropy_99=[entropy - width, entropy + width],
                ordinary_score=reference_score,
            )
        )
    secants = {}
    for h in (1 / 64, 1 / 32):
        a, b = [
            next(r for r in rows if r["name"] == "unscaled_volume" and r["t"] == z)
            for z in (-h, h)
        ]
        low, hi = (
            (b["entropy_99"][0] - a["entropy_99"][1]) / (2 * h),
            (b["entropy_99"][1] - a["entropy_99"][0]) / (2 * h),
        )
        contrast = (b["entropy"] - a["entropy"]) / (2 * h)
        modular = (b["ordinary_score"] - a["ordinary_score"]) / (2 * h)
        rad = 4 * radius * math.log(3) / (2 * h)
        assert low > 0 and modular - rad < 2 * math.log(3) < modular + rad
        secants[str(h)] = dict(
            entropy=contrast,
            entropy_99=[low, hi],
            ordinary_modular=modular,
            ordinary_modular_99=[modular - rad, modular + rad],
        )
    return dict(
        protocol=protocol["design_sha256"],
        seed=protocol["seed"],
        shots=n,
        panels=rows,
        secants=secants,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    results = collect()
    dst = HERE / "matched-material.json"
    if cli.parse_args().write:
        dst.write_text(json.dumps(results, indent=2) + "\n")
    else:
        assert results == json.loads(dst.read_bytes())
    print(results["secants"])

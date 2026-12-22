"""Replay the twelve-port homogeneous reference against two reserved source sites."""

import argparse
import hashlib
import json
import math
import numpy as np
import run


def probabilities(t):
    s = 0.25 + t
    return np.array([s / 3] * 3 + [(1 - s) / 3] * 3)


def collect():
    p = json.loads((run.HERE / "homogeneous-protocol.json").read_bytes())
    assert (
        hashlib.sha256((run.HERE / "HOMOGENEOUS.md").read_bytes()).hexdigest()
        == p["design_sha256"]
    )
    rng = np.random.default_rng(p["seed"])
    prior = [run.bank(rng, probabilities(0)) for _ in range(12)]
    rows = []
    for ports in ([1], [8], [1, 8]):
        spectral = radius = sector = lo = hi = 0.0
        held = []
        for i in ports:
            arms = [run.bank(rng, probabilities(t)) for t in (-run.EPS, run.EPS)]
            reading, width = run.spectral(prior[i], *arms)
            pop, bottom, top = run.sector(prior[i], *arms)
            spectral += reading
            radius += width
            sector += pop
            lo += bottom
            hi += top
            held.append(arms)
        true = len(ports) * math.log(3)
        assert spectral - radius < true < spectral + radius and lo < true < hi
        rows.append(
            dict(
                ports=ports,
                arms=held,
                score=spectral,
                score_99=[spectral - radius, spectral + radius],
                sector=sector,
                sector_99=[lo, hi],
                prediction=true,
            )
        )
    return dict(
        design_sha256=p["design_sha256"], seed=p["seed"], ordinary=prior, panels=rows
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    results = collect()
    dst = run.HERE / "homogeneous.json"
    if cli.parse_args().write:
        dst.write_text(json.dumps(results, indent=2) + "\n")
    else:
        assert json.loads(dst.read_bytes()) == results
    for row in results["panels"]:
        print(row["ports"], row["score_99"], row["sector_99"])

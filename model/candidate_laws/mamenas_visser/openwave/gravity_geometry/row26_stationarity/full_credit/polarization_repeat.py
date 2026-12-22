"""Replay the higher-exposure confirmation of the unresolved polarization sign."""

import argparse
import hashlib
import json
import numpy as np
import run


def acquire(rng, p):
    hist = np.zeros(6, dtype=np.int64)
    first = 0
    for _ in range(16):
        hist += np.bincount(rng.choice(6, 2**20, p=p), minlength=6)
        first += int((rng.random(2**20) < sum(p[:3])).sum())
    return dict(six=hist.tolist(), first=first, second=2**24 - first)


def repeat():
    protocol = json.loads((run.HERE / "repeat-protocol.json").read_bytes())
    assert (
        hashlib.sha256((run.HERE / "POLARIZATION_REPEAT.md").read_bytes()).hexdigest()
        == protocol["design_sha256"]
    )
    rng = np.random.default_rng(protocol["seed"])
    banks = [
        acquire(rng, run.stock(0, "polarization", t)) for t in (0.0, -run.EPS, run.EPS)
    ]
    score, width = run.spectral(*banks)
    sector, low, hi = run.sector(*banks)
    assert 0 < score - width < 0.25584278811 < score + width and low < 0 < hi
    return dict(
        seed=protocol["seed"],
        trials_per_bank=2**24,
        banks=banks,
        score=score,
        score_99=[score - width, score + width],
        sector=sector,
        sector_99=[low, hi],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    data = repeat()
    dst = run.HERE / "polarization-repeat.json"
    if cli.parse_args().write:
        dst.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(dst.read_bytes()) == data
    print(
        "Repeated polarization and independent sector estimates",
        data["score_99"],
        data["sector_99"],
    )

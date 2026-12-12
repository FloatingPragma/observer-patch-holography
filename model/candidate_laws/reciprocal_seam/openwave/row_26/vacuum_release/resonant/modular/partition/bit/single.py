"""One spectator owner and a parity measurement on a fresh copy."""

from collections import defaultdict
from hashlib import sha256
import json
from math import log
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
ROWS = runpy.run_path(str(HERE.parent / "partition.py"))["instrument"]()
BETA = log(1.5)


def channel(rates, split):
    """Each tag sends one of several reports, independently of parity."""
    result = defaultdict(lambda: [0.0, 0.0])
    for z, branch in ROWS:
        p = {"quiet": 0, "exit": 0.5, "pair": 0.5}[branch]
        if branch == "pair":
            # Both words in the pair have this triple. Each occurs with
            # probability 1/10. The odd joint probability is 1/10 - x/2.
            p -= 2.5 * rates[int(z[1] == 0)]
        for letter, weight in split(z).items():
            result[letter][0] += (1 - p) * weight / 10
            result[letter][1] += p * weight / 10
    return dict(result)


def entropy(probs):
    return -sum(p * log(p) for p in probs if p > 0)


def read(records):
    p = sum(odd for even, odd in records.values())
    bulk = entropy([p, 1 - p])
    joint = entropy(v for pair in records.values() for v in pair)
    return p, bulk, joint - bulk


def replay():
    data = json.loads((HERE.parents[1] / "readings.json").read_text())
    run = data["run"]
    folder = HERE.parents[6] / "runs"
    for key, file in (("manifest_sha256", "manifest.json"),
                      ("archive_sha256", "level4-seed2026120113.npz")):
        if sha256((folder / file).read_bytes()).hexdigest() != run[key]:
            raise ValueError("Run changed")
    meters = dict(flank=lambda z: {int(z[0] == 1): 1},
                  opposite=lambda z: {int(z[1] == 1): 1},
                  erased=lambda z: {0: 1})
    out = {}
    rows = data["rows"]
    for name in ("ordinary", "same_weak_light", "same_work", "even", "odd"):
        r = rows[name]
        rates = [v / 5 for v in r["sum_currents"]]
        gap = r["energy"] - 52
        experiment = {}
        for meter, split in meters.items():
            base = read(channel([0, 0], split))
            records = channel(rates, split)
            p, bulk, cost = read(records)
            if abs(5 * (p - base[0]) - gap) > 1e-7:
                raise ValueError("Work disagrees")
            experiment[meter] = {
                "even_odd_by_bit": [[round(v, 11) for v in records[i]]
                                    for i in sorted(records)],
                "five_setting_loss": round(5 * (base[2] - cost), 11),
                "five_setting_entropy_gain": round(5 * (bulk - base[1]), 11),
            }
        out[name] = dict(predictions=experiment,
                         linear_gain=round(-2.5 * BETA * sum(rates), 11))
    return dict(run=run, cases=out)


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))

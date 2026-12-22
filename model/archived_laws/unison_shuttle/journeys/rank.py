"""Exploratory one-degree upper tail for a rank-deficient mean. See MOMENT.md."""

from hashlib import sha256
import json

from scipy.stats import chi2

from .audit_moment import DESIGNS
from .survey import HERE, SEEDS


def run():
    raw = (HERE / "moment.json").read_bytes()
    saved = json.loads(raw)["histories"]
    results = {}
    for seed in SEEDS:
        table = {}
        for name in DESIGNS:
            values = saved[seed][name]["singular"]
            table[name] = float(chi2.sf(min(values), 1))
        results[seed] = table
    return dict(
        moment=sha256(raw).hexdigest(),
        exploratory=True,
        cutoff=0.01 / 120,
        sensitivity=0.01 / 180,
        histories=results,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))

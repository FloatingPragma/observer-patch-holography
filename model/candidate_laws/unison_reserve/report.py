"""Identify the supply from the two remote counters before comparing closing readings."""

from pathlib import Path
import sys
import json
from hashlib import sha256
from scipy.stats import binom
from .law import require
from .release import bookings


def interval(trials, clicks):
    """Invert the equal-tail binomial tests for an unknown integer signal."""
    k = 0
    values = []
    while binom.cdf(clicks, 2 * trials * k, 0.5) >= 0.025:
        if binom.sf(clicks - 1, 2 * trials * k, 0.5) >= 0.025:
            values.append(k)
        k += 1
    return values


def report(path):
    raw = Path(path, "manifest.json").read_bytes()
    doc = json.loads(raw)
    rows = doc["results"]
    require(
        doc["law"] == "Unison Reserve" and [r["case"] for r in rows] == list(bookings()), "panel"
    )
    arms = []
    for extra in (0, 2):
        for repeat in (0, 1):
            selected = [
                r for r in rows if r["case"]["extra"] == extra and r["case"]["repeat"] == repeat
            ]
            n = len(selected)
            clicks = sum(r["clicks"] for r in selected)
            counts = [sum(r["response"][i] for r in selected) for i in range(2)]
            require(sum(counts) == clicks and n == 64, "counts")
            arms.append(
                dict(
                    extra=extra,
                    repeat=repeat,
                    receivers=counts,
                    mean=clicks / n,
                    remaining=interval(n, clicks),
                    field=sum(r["final"] for r in selected) / n,
                    field_se=(3 / n) ** 0.5,
                )
            )
    runs = []
    for level in (0, 1):
        chosen = [r for r in rows if r["case"]["level"] == level and r["case"]["repeat"] is None]
        stats = {
            k: sum(r[k] for r in chosen)
            for k in (
                "changes",
                "odd",
                "blocked",
                "exposed",
                "gain_fair",
                "gain_no_wave",
                "clicks",
                "field_samples",
                "field_ss",
                "writes",
            )
        }
        runs.append(dict(level=level, settled=len(chosen), **stats))
    return dict(sha256=sha256(raw).hexdigest(), arms=arms, ordinary=runs)


if __name__ == "__main__":
    print("Unison Reserve. The final law remains open.")
    print(json.dumps(report(sys.argv[1]), indent=2))

"""A separation certificate with repeated native meetings on an alternating path."""

from fractions import Fraction as F
import json
from pathlib import Path

from flint import acb, arb, ctx

from ...dynamics import Sector
from . import neutral_reach

OUT = Path(__file__).with_suffix(".json")


def ladder(radius, digits, sign):
    """Enclose the two boundary errors and all overlapping ladder phase gaps."""
    with ctx.workdps(220):
        b = arb(sign) / 36
        g = arb.pi() / 4
        w = (g**2 + b**2 / 4).sqrt()
        s = g * w.sin() / w
        r = (1 - s**2).sqrt()
        phase = acb(0, -b / 2).exp()
        nxt, here = acb(0), acb(1)
        largest = arb(1)
        for j in range(radius, 0, -1):
            nxt, here = here, -2 * phase * (b * j).sin() / s * here - nxt
            if abs(here) > largest:
                largest = abs(here)
        # Largest |R_j| is a lower bound on the norm before normalization.
        assert 2 * s / (r * largest) < arb(1) / 10**digits
        for k in range(1, 2 * radius + 2):
            z = acb(0, k * b).exp()
            assert abs(1 - z) > arb(1) / 500 and abs(1 + z) > arb(1) / 500


def certificate(radius, digits, age):
    for sign in (-1, 1):
        ladder(radius, digits, sign)
    err = F(1, 10**digits)
    gram = (8 * radius + 6) * 1000 * err
    norm = 1 + gram  # upper bound on ||V||
    loss = (2 + gram) * gram + 4 * age * norm**3 * err
    outside = loss**2
    limit = 4 * radius + 3
    mean = limit + (2 * age + 1) * outside
    # Strict upper bounds, scaled by the named powers of ten.
    return {
        "radius": radius,
        "column_defect": f"1e-{digits}",
        "min_phase_chord_lower": "1/500",
        "gram_error": str(gram),
        "writes": age,
        "separation_links": limit,
        "outside_times_10pow30": int(outside * 10**30) + 1,
        "mean_links_times_10pow6": int(mean * 10**6) + 1,
        "max_signed_debit_times_10pow6": int(((mean - 1) / 36 + F(355, 113)) * 10**6)
        + 1,
    }


def sector(second):
    """Actual five contact priorities, fresh CL or CC comparison on six sites."""
    holders, slots = neutral_reach.chart()
    path = holders[346:352]
    assert tuple(slots[346:351]) == (2, 1, 2, 1, 2)
    priority = json.loads(neutral_reach.f.OUT.read_bytes())["priorities"][347:352]
    order = sorted(range(5), key=priority.__getitem__)
    edges = [(path[i], path[i + 1]) for i in order]
    labels = dict.fromkeys(path, 0)
    labels[path[2]], labels[path[3]] = 1, second
    k = 1 if second == 5 else -1
    flux = [k, k, k + 1, -k, -k]
    return path, Sector(edges, labels, [flux[i] for i in order])


def readings(second):
    path, trial = sector(second)
    separations = []
    for word in trial.words:
        a, b = sorted(
            path.index(i) for i, v in zip(trial.owners, word, strict=True) if v
        )
        separations.append(b - a)
    observations = []
    for stop in (0, 1, 2):
        state = trial.evolve(stop)
        probabilities = abs(state) ** 2
        work = trial.work(state, trial.layers[max(0, stop - 1)])
        observations.append(
            {
                "links": round(float(probabilities @ separations), 12),
                "electric": round(float(probabilities @ trial.electric), 12),
                "total": round(work["total"] / 6, 12),
            }
        )
    return {"path": path, "stops": observations}


def read():
    return {
        "manifest": json.loads(neutral_reach.f.OUT.read_bytes())["manifest"],
        "CL": readings(5),
        "CC": readings(1),
        "alternating_extension_CL": [
            certificate(80, 16, 10**7),
            certificate(196, 33, 10**20),
        ],
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")

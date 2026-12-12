"""Compare both terminal work channels with the isolated-charge prediction."""

import json
from fractions import Fraction as F
from math import asin, sqrt, exp, floor, ceil
from .mixed import prices, arms, contrast, TAG, COLOUR

import numpy as np

from .bound import certify, potential, vectors
from .circuits import digest, HERE


def certificate(j):
    (lo, hi), weak, strong, rest = certify(j, vectors(j))
    second = [F("1.036486"), F("0.710700")][j]
    ratio = hi * rest / (second * weak)
    assert ratio < 1
    upper = [F("0.692301"), F("0.424296")][j]
    assert upper**2 * (1 - ratio) > hi**2 * (1 + ratio)
    low = weak / (5 * hi)
    high = (strong / lo + rest / second) / 5
    return (float(lo), float(upper)), (low, high)


def forecast(j, rate, spacing):
    n = np.arange(-40, 41)
    v = [float(potential(int(i), j)) for i in n]
    hop = np.diag(np.full(80, -0.5), 1)
    e, vec = np.linalg.eigh(hop + hop.T + np.diag(v))
    d = e[1:] - e[0]
    a = (vec[:, 1:].T @ (n * vec[:, 0])) ** 2 / 5
    static = a @ (1 / d)
    continuous = a @ (d / (d * d + rate**2))
    u = np.arange(spacing / 2, 64, spacing)
    finite = spacing * np.exp(-rate * u) @ np.sin(np.outer(u, d)) @ a
    return static, continuous, finite


def decode(bank):
    assert bank["source_sha256"] == digest(HERE / "records.json")
    assert bank["plan_sha256"] == digest(HERE / "RAMP_DESIGN.md")
    assert bank["empty_odd_colour_work_x9"] == [0, 10, 20]
    prices(
        json.loads((HERE / "records.json").read_bytes())[
            "shift_energy_and_odd_work_x18"
        ]
    )
    assert (
        bank["terminal_owner"]
        == json.loads((HERE / "records.json").read_bytes())["paths"][-1][:-1]
    )
    for k, row in enumerate(bank["terminal_word_and_tag_work_x3"]):
        n = row[0]
        assert n == k - 48
        for j, (forward, backward) in enumerate(row[1:]):
            assert forward + backward == 30 and forward - backward == 6 * n - 20 * j
    rates = (0.2, 0.35, 0.5, 0.8, 1.2)
    remaining = {(j, s, w) for s in (0.125, 0.25) for j in (0, 1) for w in rates}
    unit = bank["work_divisions"]
    eps = bank["pulse_scale"]
    assert unit == 10**11 and eps == 0.0005 and bank["clock_divisions"] == 10**20
    cert = [certificate(j) for j in (0, 1)]
    rows = []
    direct_trials = []
    diff, midpoint, ref, channel = 0.0, 0.0, 0.0, 0.0
    for item in bank["records"]:
        j, s, w = (item[k] for k in ("bias", "spacing", "inverse_time"))
        assert (j, s, w) in remaining
        remaining.remove((j, s, w))
        hits = item["hits"]
        assert len(hits) * s == 64
        u = [(i + 0.5) * s for i in reversed(range(len(hits)))]
        doses = [2 * asin(sqrt(h / bank["clock_divisions"])) / (eps * s) for h in hits]
        assert max(abs(d - exp(-w * t)) for d, t in zip(doses, u)) < 3e-6
        # Infer rate from two measured doses one action apart at the bright end.
        inferred = np.log(doses[-1] / doses[-1 - round(1 / s)])
        assert abs(inferred - w) < 1e-7
        a, b = np.array(item["tag_tag_with_final_writer_colour"]) / unit
        p, q = np.array(item["parked"]) / unit
        assert max(abs(p - q)) < 1e-10
        da, db = a[1] - a[0], b[1] - b[0]
        assert abs(da + 10 / 3) < 1e-10 and abs(db - da) < 1e-10
        material = (a[0] - b[0]) / (eps * (da + db))
        colour = (a[2] - b[2]) / (2 * eps * (10 / 9))
        # Refine the readout after the first trials. A matched fresh copy
        # receives a terminal signed write with exact probability 1/2000.
        e = F(str(eps))
        plus, minus = item["tag_tag_with_final_writer_colour"]
        direct_means, totals = [], []
        for col, gain in ((0, TAG), (2, COLOUR)):
            left, right = F(plus[col], unit), F(minus[col], unit)
            pair = arms(left, right, gain, e)
            direct_means.extend(round(float(f), 12) for f in pair)
            totals.append(float(contrast(left, right, gain, e)))
        # The +1 branch was also run directly on both pulse signs. Reflection
        # fixes −1. This gives an independent all-terminal calibration.
        measured_mix = (
            (1 - eps) * a[0] + eps * a[1] - ((1 - eps) * b[0] + eps * (2 * b[0] - b[1]))
        ) / (2 * eps * float(TAG))
        assert abs(measured_mix - totals[0]) < 1e-9
        assert abs(totals[0] - (1 + material)) < 1e-9
        assert abs(totals[1] - (1 + colour)) < 1e-9
        direct_trials.append([j, s, w, *direct_means])
        channel = max(channel, abs(totals[0] - totals[1]))
        static, continuous, finite = forecast(j, w, s)
        threshold, (lo, hi) = cert[j]
        assert lo < static < hi
        if w < threshold[0]:
            assert -material > hi / 2
        elif w > threshold[1]:
            assert -material < lo / 2
        else:
            raise ValueError("Rate interval touches the half point")
        diff = max(diff, abs(material + finite))
        midpoint = max(midpoint, abs(finite - continuous))
        ref = max(ref, abs(material + continuous))
        rows.append(
            [
                j,
                s,
                w,
                round(totals[0], 7),
                round(float(1 - continuous), 7),
                round(totals[1], 7),
                round(float(static), 7),
            ]
        )
    assert not remaining
    assert diff < 0.00001 and ref < 0.0003 and channel < 5e-8
    return {
        "certified_half_intervals": [c[0] for c in cert],
        "static_reduction_enclosures": [
            [floor(lo * 10**7) / 10**7, ceil(hi * 10**7) / 10**7]
            for _, (lo, hi) in cert
        ],
        "maximum_errors": {
            k: round(float(x), 10)
            for k, x in zip(
                ("weak_grid", "grid_to_continuum", "weak_continuum", "two_readers"),
                (diff, midpoint, ref, channel),
            )
        },
        "columns": [
            "bias",
            "spacing",
            "inverse_time",
            "tag",
            "infinite_weak",
            "colour",
            "static_reduction",
        ],
        "comparisons": rows,
        "mixed_bias_spacing_rate_tag_plus_minus_colour_plus_minus": direct_trials,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(decode(json.loads((HERE / "ramps.json").read_bytes())), indent=2))

"""Nested triple-sign disclosures and the actual one-exposure polar reader."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, sqrt
from pathlib import Path

import numpy as np

from ..skywalk import gain
from . import experiment, pairs, panel, quantum

HERE = Path(__file__).parent
SEED = 20261217143731
NEXIT = 2**42
R = F(3, 4)
G4 = F(174647593, 31605129216)


def area(r):
    return 2 * r**4 * sqrt(1 - r * r) / 105


def nested_four(r):
    """Disclosure probabilities for nonconstant and constant lists. Share one ticket."""
    m = 2 / sqrt(5)
    peak = area(m)
    if r <= m:
        return area(r) / float(G4), 0
    return 1 - (1 - peak / float(G4)) * area(r) / peak, 1 - area(r) / peak


def nonconstant(count):
    return np.array(
        [
            1 - sum(F(16 + s * int(i), 32) ** count for i in row for s in (-1, 1)) / 3
            for row in quantum.XYZ
        ],
        dtype=object,
    )


def clock(tape):
    def hits(c):
        seq = c["first_disagreement_or_tie_only"]
        assert sum(a + b for a, b in seq) == tape["renewals"]
        return sum(a for a, b in seq)

    centre, side = map(hits, tape["clocks"])
    exact = F(81 * side, 70 * centre)
    err = sqrt(13 * tape["renewals"])
    interval = [81 / 70 * (side + t * err) / (centre - t * err) for t in (-1, 1)]
    assert F(2, 3) < interval[0] < 192 * area(0.75) < interval[1] < 1
    return {
        "centre_side_counts": [centre, side],
        "ticket": str(exact),
        "ticket_interval": interval,
    }


def visible(hist, n):
    public = pairs.public(hist[None, :])[:, 0, :]
    return np.column_stack([public, n - public.sum(1)]).tolist()


def draw(rng, f, mixed, retain, shuffle=False):
    # One label, one axis, three independent signs, one extra common ticket.
    _, tab = pairs.latent(f, mixed)
    two, three = nonconstant(2), nonconstant(3)
    weights = np.array(quantum.WEIGHTS)
    if shuffle:
        two, three = (
            np.full_like(two, weights @ two),
            np.full_like(three, weights @ three),
        )
    probs = []
    for event in (two, three - two):
        a, b, c = event @ tab
        p = np.array([a / 2, b / 2, c / 2, a / 2, b / 2, c / 2, c], dtype=object)
        probs.extend([p * retain, p * (1 - retain)])
    probs = np.array(probs, dtype=object).ravel()
    assert 1 - sum(probs) == F(3, 8)
    n = ceil(F(2**39, 1) / f.gain**2)
    hist = rng.multinomial(n, np.array([*probs, F(3, 8)], float))[:-1].reshape(4, 7)
    return {
        "offers": n,
        "two": visible(hist[:2].sum(0), n),
        "raw": visible(hist.sum(0), n),
        "three": visible(hist[0] + hist[2], n),
    }


def decode(public, f, retain):
    # Blind to preparation, using only the known filter bound for the widths.
    d = float(f.gain)
    g = float(f.normal[0])
    upper = min(1, d * (g + sqrt(g * g - 1)))
    n = public["offers"]
    result = {}
    for key, mass in [
        ("two", 5 / 12),
        ("raw", 5 / 8),
        ("three", 5 / 8 * float(retain)),
    ]:
        rows = np.array(public[key])
        assert (rows.sum(1) == n).all()
        change = rows[0, :2].sum() - rows[1, :2].sum()
        scale = 18 / (d * d)
        width = scale * (upper * sqrt(52 * mass / n) + 104 / (3 * n))
        # Use each detector's own score for raw comparison and the local
        # aperture for both the two-copy control and thinned three-copy test.
        coeff = 1 / 192 if key == "raw" else float(retain) / 192
        result[key] = [scale * change / n / coeff, width / coeff]
    return result


def centre(rng, f, mixed):
    _, tab = pairs.latent(f, mixed)
    # One in seven automatic. Otherwise test two signs for disagreement.
    gate = (1 + 6 * nonconstant(2)) / 7
    assert np.array(quantum.WEIGHTS) @ gate == F(1, 2)
    a, b, c = gate @ tab
    data = []
    for p in [2 * (a + c), 2 * (b + c)]:
        up, _ = gain.exit_law(4, float(p))
        data.append(int(rng.binomial(NEXIT, round(float(up), 14))))
    return data


def polar(counts, n, clock, d, x_factor=1.0):
    # From each accepted-polar frequency invert the four-exit response.
    half = sqrt(13 / n)

    def recover(q):
        y = 0.5 + (q - 0.5) / clock
        return 1 / (1 + ((1 - y) / y) ** 0.25)

    hi, lo = counts
    return [
        42
        * 4
        * 18
        / (d * d * x_factor)
        * (recover(hi / n + t * half) - recover(lo / n - t * half))
        for t in (-1, 0, 1)
    ]


def previous(tape, mixed, index):
    row = tape["rows"][index]
    receipt = row["mixed" if mixed else "main"]
    n = 2 * tape["N"]
    counts = [
        n - sum(r[-1] for r in receipt[key]["signs_and_blanks"])
        for key in ["high", "low"]
    ]
    # Receiver at reversed XY, not a tilt of the source. Use its programmed
    # clock inside the known admission map. Preserve the independent X/Y signal.
    x = np.array([float(F(t)) for t in row["normal"][1:]]) / float(F(row["normal"][0]))
    factor = 1 - 6 * (x @ np.array([0.6, 0.8, 0])) ** 2
    return polar(counts, n, row["clock"], 1, factor)


def run():
    rng = np.random.default_rng(SEED)
    data = {}
    for name in ["local", "transverse"]:
        buf = (HERE / f"{name}.json").read_bytes()
        data[name] = (json.loads(buf), sha256(buf).hexdigest())
    tape = data["local"][0]
    assert tape["manifest"] == panel.sky.registration()["manifest"]
    tick = clock(data["transverse"][0])
    retain = F(tick["ticket"])
    results = {
        "seed": SEED,
        "manifest": tape["manifest"],
        "links": {k: v[1] for k, v in data.items()},
        "clock": tick,
        "ideal": area(0.75),
        "exit_trials": NEXIT,
        "maximum_four": str(G4),
        "peak_gain": area(2 / sqrt(5)),
    }
    first, *_, last = panel.settings()
    for name, f in (("rest", first), ("source_XY", last)):
        trials = []
        for mixed in map(bool, rng.permutation(2)):
            offer = draw(rng, f, mixed, retain)
            readings = decode(offer, f, retain)
            out = {"public": offer, "normalized": readings}
            if name == "rest":
                out["polar"] = previous(tape, mixed, 0)
                out["receiver_XY"] = previous(tape, mixed, -1)
            else:
                out["exit_counts"] = centre(rng, f, mixed)
                out["polar"] = polar(out["exit_counts"], NEXIT, 1, float(f.gain))
            _, signs = panel.observe(f, mixed)
            expected = float(signs @ signs) / float(f.gain) ** 2
            out["after_decode"] = {"mixed": mixed, "target": expected}
            trials.append(out)
        results[name] = trials
    shuffled = draw(rng, last, False, retain, True)
    results["shuffle"] = {
        "public": shuffled,
        "normalized": decode(shuffled, last, retain),
    }
    return experiment.rounded(results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = run()
    file = HERE / "local_entropy.json"
    if parser.parse_args().write:
        file.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        assert data == json.loads(file.read_text())
    print(data["clock"])
    for name in ("rest", "source_XY"):
        for row in data[name]:
            print(name, {k: v for k, v in row.items() if k != "public"})
    print("shuffle", data["shuffle"]["normalized"])

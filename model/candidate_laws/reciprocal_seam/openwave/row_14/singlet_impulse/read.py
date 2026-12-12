"""Kicks, co-moving aperture cuts and transition weights on the two frozen OW-13 rays."""

import argparse
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import pairwise
import json
from math import cos, floor, pi, sin
from pathlib import Path
import numpy as np
from ....electric import CHARGE_THIRDS, swap_term
from ...row_02.charged_recoil_grating import closed_rims as rings
from ...row_13.fragment_threshold import free_fragments as ff, joint, wide_paths

HERE = Path(__file__).resolve().parent
OUT = HERE / "readings.json"
WIDTH = 12
X = np.arange(WIDTH)
# The metric is fixed up to scale by the five adjacent colour exchanges.
METRIC = np.array([18, 6, 6, 2, 1], dtype=object)
SIGNALS = {"load": [1, 5], "colours": [1]}
S, _, _, D = ff.colour_matrices((2, 2, 2))


def tag():
    ident = np.eye(5, dtype=object)
    num, den = ident, 1
    for i, j in joint.PAIRS:
        a, d = ident, 1
        for k in [*range(i, j), *range(j - 2, i - 1, -1)]:
            assert np.array_equal(METRIC[:, None] * S[k], (METRIC[:, None] * S[k]).T)
            a, d = a @ S[k], d * D
        num, den = num @ (ident * d - a), den * 2 * d
    assert np.array_equal(num @ num, den * num)
    assert np.array_equal(METRIC[:, None] * num, (METRIC[:, None] * num).T)
    return num, den


def path(archive, table):
    manifest = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    assert (
        sha256(manifest.read_bytes()).hexdigest()
        == table["manifest_sha256"]
        == rings.MANIFEST
    )
    survey = table["enrollment"]
    old = json.loads((rings.HERE / "closed-enrollment.json").read_bytes())
    extra = old["oriented_gates_owner_peer_slots_rank_receipts_flux"]
    assert old["manifest_sha256"] == rings.MANIFEST
    if archive:
        assert rings.enroll(archive) == old
        assert wide_paths.survey(archive) == survey
    order = [*reversed(survey["target"]), *survey["reference"][:2]]
    for a, b in pairwise(order):
        assert any({a, b} == {g[0], g[1]} and g[4] > 0 for g in survey["gates"] + extra)
    return order


def profile(w, centre):
    """Integer centroid and exact distances in units of 1/N."""
    if centre == "midpoint":
        n = 2
        dx = np.tile(2 * X - 11, (len(w), 1))
    else:
        active = np.isin(w, SIGNALS[centre])
        n = int(active[0].sum())
        dx = n * X[None, :] - (active @ X)[:, None]
    return dx, n


def cuts(w, q, prob, centre):
    dx, n = profile(w, centre)
    weights = [0] * (11 * n + 1)
    for row, charge, p in zip(abs(dx), q, prob, strict=True):
        if p:
            for k, x in zip(row, charge, strict=True):
                weights[k] += int(x) * int(p)
    norm = 3 * sum(prob)
    assert sum(weights) == 0
    m2 = F(sum(i * i * a for i, a in enumerate(weights)), norm * n * n)
    return dict(
        second_moment=str(m2),
        second=float(m2),
        enclosed=[float(F(sum(weights[: j * n + 1]), norm)) for j in range(12)],
        cosine=[
            sum(float(F(a, norm)) * cos(k * i / n) for i, a in enumerate(weights))
            for k in (pi / 12, pi / 6)
        ],
        signed_at_distance_over_n=[
            float(F(a, norm))
            for a in weights[
                : 1 + max((i for i, a in enumerate(weights) if a), default=0)
            ]
        ],
        n=n,
    )


def impulse(a, n):
    p = pi / 2
    return dict(
        amplitude=str(a),
        carriers=n,
        curvature=float(a / n**2),
        work_at_half_pi=float(a) * (1 - cos(p / n)),
        velocity_at_half_pi=float(a) * sin(p / n) / n,
    )


def response(positions, weights, a, n, threshold, mu, sigma):
    """Energy carried by the first derivative of the impulse, orthogonal to the ray."""
    norm = sum(weights)
    centre = F(int(weights @ positions), norm * n)
    variance = F(int(weights @ (positions**2)), norm * n * n) - centre**2
    length = max(abs(F(int(x), n) - centre) for x in [positions.min(), positions.max()])
    minimum = a / (2 * n * n) - sigma * length**2
    assert minimum > 0 and threshold > mu
    ratio = max(F(0), 1 - (threshold - mu) * variance / minimum)
    return dict(
        **impulse(a, n),
        mean=float(centre),
        variance=float(variance),
        threshold_upper=float(threshold),
        tangent_energy_lower=str(minimum),
        high_work_fraction_min_ppm=floor(10**6 * ratio),
    )


def bank(label, lowers, table, prior):
    trial = gzip.decompress((ff.HERE / f"{label}-ray.i64.gz").read_bytes())
    row = table["sources"][label]
    assert (
        sha256(trial).hexdigest()
        == prior["trial_sha256"]
        == row["whole"]["12"]["trial_i64_sha256"]
    )
    z = np.frombuffer(trial, dtype="<i8").astype(object).reshape(-1, 5)
    words = ff.placements(WIDTH, 6, lowers, 0)
    w = np.array(words)
    loc = {b: i for i, b in enumerate(words)}
    weights = ((z * METRIC) * z).sum(axis=1)
    norm = sum(weights)
    q = np.array(CHARGE_THIRDS)[w]
    flux = q.cumsum(axis=1)
    total = 6 - 3 * lowers
    assert np.all(flux[:, -1] == total)
    # The charge used by the response is the difference of the two facing readings.
    signed = np.diff(flux, axis=1, prepend=0)
    assert np.array_equal(q, signed)
    P, d = tag()
    joint_w = ((z @ P.T) * METRIC * z).sum(axis=1) * np.array(
        [joint.association(b, lowers) for b in words]
    )
    assert F(sum(joint_w), norm * d) == F(prior["joint_probability"])
    values = {"load": [], "colours": []}
    blank = []
    field = F(weights @ (flux[:, :-1] ** 2).sum(axis=1), 18 * norm)
    assert field == F(prior["electric_energy"])
    energy = field
    for j in range(11):
        pair = w[:, j : j + 2]
        peers = []
        for i, b in enumerate(words):
            other = loc[(*b[:j], b[j + 1], b[j], *b[j + 2 :])]
            assert swap_term(b[j], b[j + 1], int(flux[i, j])).flux == flux[other, j]
            peers.append(other)
        prod = (z * METRIC * z[peers]).sum(axis=1)
        # Equal colour sites need an internal adjacent transposition.
        corr = 0
        both = (pair == 1).all(axis=1)
        ranks = (w[:, :j] == 1).sum(axis=1)
        for k, A in enumerate(S):
            hit = both & (ranks == k)
            v = z[hit]
            corr += int(
                ((v * METRIC) * (v @ (D * np.eye(5, dtype=object) - A).T)).sum()
            )
        energy += F((norm - sum(prod)) * D + corr, 2 * norm * D)
        for name, ls in SIGNALS.items():
            crossing = np.isin(pair, ls).sum(axis=1) == 1
            values[name].append(F(sum(prod[crossing]), 2 * norm))
        blank.append(F(sum(weights[(pair == 0).all(axis=1)]), norm))
    assert energy == F(prior["expected_energy"])
    threshold = F(min(x[1] for x in row["fragments"]["12"].values()), 10000)
    info = prior["subthreshold_persistence"]
    sigma = F(info["sigma_upper"])
    assert sigma**2 >= F(info["exact_variance"])
    results = dict(
        sha256=prior["trial_sha256"],
        mean_energy=str(energy),
        electric_energy=str(field),
        joint_pass=float(F(sum(joint_w), norm * d)),
    )
    for name, ls in SIGNALS.items():
        active = np.isin(w, ls)
        n = int(active[0].sum())
        assert np.all(active.sum(axis=1) == n)
        results[name] = response(
            active @ X, weights, sum(values[name]), n, threshold, energy, sigma
        )
        results[name]["link_amplitudes"] = list(map(float, values[name]))
    if label == "charged":
        # A uniform neutral spectator in one of five vacant slots.
        a = (4 * sum(values["load"]) + sum(blank)) / 5
        results["with_upper"] = dict(
            **impulse(a, 8), empty_pair_count=float(sum(blank))
        )
    else:
        results["apertures"] = {
            name: {
                sel: cuts(w, signed, v, name)
                for sel, v in [("all", weights), ("joint", joint_w)]
            }
            for name in [*SIGNALS, "midpoint"]
        }
    return results


def read(archive=None):
    table = json.loads((ff.HERE / "wide-paths.json").read_bytes())
    prior = json.loads((ff.HERE / "native-rays.json").read_bytes())
    assert prior["manifest_sha256"] == table["manifest_sha256"]
    result = dict(
        release=table["release"],
        manifest_sha256=table["manifest_sha256"],
        path=path(archive, table),
    )
    for label, count in [("neutral", 2), ("charged", 1)]:
        result[label] = bank(label, count, table, prior["sources"][label])
    gap = F(result["neutral"]["mean_energy"]) - F(result["charged"]["mean_energy"])
    result["neutral_minus_charged"] = [float(gap - F(d, 2)) for d in [0, 1, 2]]
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    result = read(args.archive)
    if args.write:
        assert args.archive is not None
        with OUT.open("x") as f:
            f.write(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(OUT.read_bytes())
    print(result["neutral_minus_charged"])

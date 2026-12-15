"""Six terminal reports keep all information about the calibrated source."""

from itertools import combinations
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from . import source_bounds as sb
from . import source_arms as arms
from . import source_metric as sm

OUT = Path(__file__).with_suffix(".json")
BINS = ("ABEF", "C", "D", "G", "H", "I")
SITE = sm.m.NAMES
EPS = "2e-10"


def channel(bins=BINS):
    k = np.array([[int(c in s) for c in SITE] for s in bins])
    assert np.all(k.sum(0) == 1)
    return k


def pair_loss(p, u, i, j):
    return p[i] * p[j] * (u[i] - u[j]) ** 2 / (p[i] + p[j])


def certify(entry):
    low, high = ([arb(val, EPS) for val in arm[0]] for arm in entry["frequencies"])
    p = [(a + b) / 2 for a, b in zip(low, high, strict=True)]
    u = [6 * (b - a) / m for a, b, m in zip(low, high, p, strict=True)]
    assert all(z > 0 for z in p)
    candidates = []
    for i, j in combinations(range(len(p)), 2):
        if SITE[i] in BINS[0] and SITE[j] in BINS[0]:
            continue
        loss = pair_loss(p, u, i, j)
        assert loss > arb("1e-6")
        candidates.append((float(loss.mid()), SITE[i] + SITE[j], loss))
    candidates.sort()
    assert candidates[0][2] < candidates[1][2]
    return dict(
        scores=[float(m.mid()) for m in u],
        source_information=float(
            sum(a * b * b for a, b in zip(p, u, strict=True)).mid()
        ),
        nearest_pair=candidates[0][1],
        nominal_loss=candidates[0][0],
        excluded_pairs=len(candidates),
    )


def spatial_loss(forms, x, v, step):
    """Extra information about s when the launch sign is known."""

    def launch(y):
        z = sm.m.feature(y)
        p, b = z @ np.array(forms) @ z
        return p / p.sum(), b / p

    p, u = launch(x + step * v)
    q, w = launch(x - step * v)
    return np.sum(p * q / (p + q) * (u - w) ** 2) / (2 * step**2)


def pool(forms, k):
    return np.einsum("oi,aijk->aojk", k, forms)


def report():
    data = sb.read()
    cases = []
    for entry, ((tag, j), forms) in zip(data["panels"], arms.observed(), strict=True):
        assert (tag, j) == (entry["tag"], entry["initial_GH"])
        with ctx.workprec(128):
            result = certify(entry)
        result.update(
            tag=tag,
            initial_GH=j,
            full=sm.scalar(forms, x=arms.ZERO),
            six=sm.scalar(pool(forms, channel()), x=arms.ZERO),
            loss_comparison=[
                float(spatial_loss(forms, arms.ZERO, np.array([1.0, -1.0, 1.0]), step))
                for step in (0.25, 0.125, 0.0625)
            ],
            tangent=float(
                np.array([1, -1, 1])
                @ sm.metric(sm.records(forms, x=arms.ZERO))
                @ np.array([1, -1, 1])
            ),
        )
        cases.append(result)
    return dict(
        scope="Fixed pooling of terminal positions on the calibrated affine source family.",
        manifest_sha256=data["manifest_sha256"],
        terminal_cut=data["frequency_cut"],
        frequency_abs_error=EPS,
        deterministic_loss_floor=1e-6,
        bins=BINS,
        site_order=SITE,
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))

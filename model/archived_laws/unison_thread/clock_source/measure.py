"""Source meter intervals and expected clock sensitivity. No recorded signs."""

from math import sqrt
import json
import numpy as np
from scipy.optimize import brentq
from scipy.stats import ncx2

from ...chime import ports
from ...unison_spindle.law import RATIO
from ...unison_weave.law import PLUS, TEST
from ..passage import phase, settle
from ..turnaround import forecast
from . import read


def meter(c, y, multiplicity, remove_offsets):
    """Sufficient statistics by occupancy. A repeated seam is still one draw."""
    groups = {}
    for k in (1, 2):
        mask = multiplicity == k
        dof = int(mask.sum())
        x = np.where(mask, c, 0.0)
        z = np.where(mask, y, 0.0)
        if remove_offsets:
            n = mask.sum(0)
            dof -= int(np.count_nonzero(n))
            for a in (x, z):
                a -= mask * (a.sum(0) / np.maximum(n, 1))
        groups[k] = np.array([dof, np.sum(x * x) / 3, np.sum(z * z) / 3])
    return groups


def lower(v, dof):
    """Lower confidence endpoint for noncentrality, at probability 0.005."""
    if dof == 0 or ncx2.sf(v, dof, 0) >= 0.005:
        return 0.0
    return float(brentq(lambda z: ncx2.sf(v, dof, z) - 0.005, 0, 2 * v))


def combine(blocks):
    expected = measured = variance = floor = 0.0
    groups = {}
    for k in (1, 2):
        dof, predicted, v = sum(b[k] for b in blocks)
        bound = lower(v, int(dof))
        scale = k / 8
        expected += scale * predicted
        measured += scale * (v - dof)
        variance += scale**2 * 2 * (dof + 2 * predicted)
        floor += scale * bound
        groups[str(k)] = dict(
            df=int(dof), statistic=v, predicted_noncentrality=predicted, lower=bound
        )
    return dict(
        predicted=expected,
        measured=measured,
        sd=sqrt(variance),
        lower=floor,
        groups=groups,
    )


def design(info, tape, rows, exposures):
    """Bernoulli score directions divided by the standard deviation of a sign bit."""
    tangent = np.zeros((5, 5))
    tangent[:3, :3] = np.eye(3) - np.outer(ports.N[1], ports.N[1])
    doublet = RATIO * np.diag([0, 0, 0, 1, 1])
    sequences = forecast.transforms(info, tape, rows)
    # Only the crossing angles enter, not the coefficient fitted to meter averages.
    angles = phase.exposure(info, tape)[2]
    result = []
    for r, q, seq in zip(rows, exposures, sequences, strict=True):
        v = np.zeros((5, 8), complex)
        v[:, 0] = PLUS
        t = 0
        for name, gate, _ in seq:
            v = gate @ v
            if name != "free":
                continue
            t += 1
            weights = np.array([1, t in r["movement"], q[t - 1]])
            for index, operator in enumerate((tangent, doublet)):
                v[:, 1 + index : 7 : 2] += np.outer(
                    (-1j * np.pi / 6) * (operator @ v[:, 0]), weights
                )
        if t != r["t"] or len(q) != t:
            raise ValueError("incomplete exposure")
        v[:3, 7] = 1j * phase.angles(r, angles)[0] * v[:3, 0]
        a = TEST[r["j"] % 2].conj() @ v
        p = abs(a[0]) ** 2
        if not 0 < p < 1:
            raise ValueError("singular sign probability")
        result.append(2 * (a[0].conj() * a[1:]).real / sqrt(p * (1 - p)))
    return np.stack(result)


def sensitivity(designs):
    x = np.vstack(designs)
    nuisance = x[:, [0, 1, 2, 3, 6]]
    source = x[:, 4:6]
    residual = source - nuisance @ np.linalg.lstsq(nuisance, source, rcond=None)[0]

    def information(z):
        sv = np.linalg.svd(z, compute_uv=False)
        common = float(np.linalg.norm(z.sum(1)) ** 2)
        if np.linalg.matrix_rank(z) < 2:
            raise ValueError("unidentified source response")
        covariance = np.linalg.inv(z.T @ z)
        return dict(
            singular_values=sv.tolist(),
            common_information=common,
            common_se=1 / sqrt(common),
            separate_se=np.sqrt(np.diag(covariance)).tolist(),
            tangent_information_after_doublet=float(1 / covariance[0, 0]),
        )

    return dict(
        rank=int(np.linalg.matrix_rank(x)),
        smallest_individual_doublet_score=float(np.min(np.abs(x[:, 5]))),
        fixed=information(source),
        free=information(residual),
    )


def one(name):
    info, tape, rows = read.delivery(name)
    ends, field = read.central(info, tape)
    q, multiplicity = read.sampled(ends, field, rows)
    avg = (tape["lo"] + tape["hi"]) / 2
    raw = meter(field, avg, multiplicity, False)
    centered = meter(field, avg, multiplicity, True)
    values = np.concatenate(q)
    if int(multiplicity.sum()) != 3 * len(values):
        raise ValueError("incomplete edge budget")
    if abs(values.sum() - combine([raw])["predicted"]) > 1e-9:
        raise ValueError("different local and edge costs")
    return values, raw, centered, design(info, tape, rows, q)


def summary(items):
    costs, raw, centered, designs = zip(*items, strict=True)
    q = np.concatenate(costs)
    return dict(
        signs=sum(map(len, designs)),
        path_writes=len(q),
        rms=sqrt(np.mean(q**2)),
        absolute=combine(raw),
        varying=combine(centered),
        fisher=sensitivity(designs),
    )


def report():
    records = {k: one(k) for k in settle.cases(phase.ROOT, True)}
    return dict(
        plan=settle.digest(read.HERE / "PLAN.md"),
        view=settle.digest(phase.ROOT / "hashes.json"),
        release_list=settle.digest(phase.HERE / "calibration.json"),
        panels={
            level: summary([r for k, r in records.items() if k.startswith(level)])
            for level in ("L3", "L2")
        },
        starts={k: summary([r]) for k, r in records.items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=1))

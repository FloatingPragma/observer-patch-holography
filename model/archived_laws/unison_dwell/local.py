"""Home 0, first edge. Compare terminal displacements and transfer-triggered signs."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

from ..chime import memory
from ..unison import versions
from ..unison.round_screen import geometry, law
from . import read
from .action import BOOKINGS
from .law import RUNS, busy

GRID = np.arange(20) / 20


def motion(delta, rate, g, bits, reserve):
    """One endpoint pair per write. No estimate of an opening state."""
    h, s = law.H, law.S
    d = 1 - reserve * bits
    q = delta - h * ((rate * d) @ g)
    v = 2 / s + (s / 2) * (g @ g) + (h**2 / (2 * s)) * (d**2 @ (g**2))
    # The observed rate shares an error with q. Remove this covariance before
    # using the direction of the rate as an auxiliary sign.
    w = (bits * rate) @ g
    orthogonal = w + (h / (2 * s)) * ((d * bits) @ (g**2)) * q / v
    u = q / np.sqrt(v)
    return u, np.where(orthogonal < 0, -u, u)


def hand(signs, bits, reserve):
    """Home 0 uses the X basis. Read and reset only on actual transfers."""
    which = np.flatnonzero(signs)
    exposure = np.cumsum(1 - reserve * bits.mean(axis=1))
    angle = versions.THETA * np.diff(np.r_[0, exposure[which]])
    p = (1 + signs[which] * np.cos(angle)) / 2
    # Exact zeros at an integral multiple of pi, independent of roundoff.
    multiples = np.rint(angle / np.pi)
    aligned = np.abs(angle - multiples * np.pi) < 1e-11
    p[aligned] = (1 + signs[which][aligned] * (-1.0)**multiples[aligned]) / 2
    return which, p


def observe(root, level, seed):
    key = f"L{level}-{seed}"
    log, data, hands, receipts = read.receive(Path(root) / key)
    if log["level"] != level or log["stop_flags"][-1] == 3 or data["rate"][:, :, 3].any():
        raise ValueError("expected complete unlaunched history")
    surface = geometry.chart(log["faces"])
    edges, _, slots, _ = memory.chart(log)
    if not np.array_equal(surface.edges, edges):
        raise ValueError("wrong edge numbering")
    edge = int(slots[0, 0])
    ends, face = edges[edge], np.asarray(log["faces"][0])
    r = data["rate"][:, :, 1]
    bit = np.zeros_like(r)
    bit[1:] = busy(r[:-1])
    if not np.array_equal(bit[:, face], data["lab"][:, 0]):
        raise ValueError("home 0 share disagrees with its earlier rate")
    y = (data["lo"][:, edge] + data["hi"][:, edge]) / 2
    g = read.matrices(surface)[0][edge, ends]
    return dict(key=key, receipts=receipts, edge=edge, ends=ends.tolist(),
                delta=data["close"][:, edge] - y, rate=r[:, ends], g=g,
                signs=hands[:, 0], bits=(bit[:, ends], bit[:, face]),
                opposite=(bit[:, surface.opposite[ends]], bit[:, surface.opposite[face]]))


def forecast(row, reserve, opposite=False):
    eb, fb = row["opposite" if opposite else "bits"]
    u, signed = motion(row["delta"], row["rate"], row["g"], eb, reserve)
    which, p = hand(row["signs"], fb, reserve)
    return dict(u=u, signed=signed, at=which, p=p)


def combine(predictions, part):
    # Use every event in the requested window. Never reset at the split.
    u, signed, probs = [], [], []
    for pred in predictions:
        n = len(pred["u"])
        start = n // 2 if part == "late" else 0
        stop = n // 2 if part == "early" else n
        u.extend(pred["u"][start:stop])
        signed.extend(pred["signed"][start:stop])
        probs.extend(pred["p"][(start <= pred["at"]) & (pred["at"] < stop)])
    return np.array(u), np.array(signed), np.array(probs)


def stats(predictions, part):
    u, signed, p = combine(predictions, part)
    n = len(u)
    if not n:
        raise ValueError("empty motion window")
    total = float(u @ u)
    z = float(np.sum(signed) / np.sqrt(n))
    return dict(writes=n, q2_per_write=total/n,
                q2_two_tail=float(2 * min(chi2.cdf(total, n), chi2.sf(total, n))),
                signed_z=z, signed_two_tail=float(2 * norm.sf(abs(z))),
                signs=len(p), brier=float(np.mean((1 - p)**2)) if len(p) else None)


def analyze(rows):
    # Only early home 0 signs choose the reserve. Motion is never fit.
    local = [[forecast(r, a) for r in rows] for a in GRID]
    log_likelihood = []
    for preds in local:
        _, _, p = combine(preds, "early")
        log_likelihood.append(np.log(p).sum() if np.all(p > 0) else -np.inf)
    best = int(np.argmax(log_likelihood))
    if not np.isfinite(log_likelihood[best]):
        raise ValueError("all grid points excluded by the signs")
    relative = np.exp(np.array(log_likelihood) - log_likelihood[best])
    confidence = GRID[relative >= relative.mean()/20]
    # Intersect a 97.5% early sign set and a 97.5% late drift set. Each is a
    # pointwise test of a specified reserve, so inversion needs no grid penalty.
    z = np.array([stats(preds, "late")["signed_z"] for preds in local])
    common = GRID[(relative >= relative.mean()/40) & (2 * norm.sf(abs(z)) >= .025)]
    variants = dict(fixed=local[0], half=local[10],
                    antipodal_half=[forecast(r, 0.5, True) for r in rows],
                    from_early_signs=local[best])
    details = []
    for j, row in enumerate(rows):
        t = np.flatnonzero(row["signs"])
        details.append(dict(key=row["key"], receipts=row["receipts"], edge=row["edge"],
                            corners=row["ends"], writes=len(row["signs"]),
                            resets=[[int(i+1), int(row["signs"][i])] for i in t],
                            late={k: stats([v[j]], "late") for k, v in variants.items()}))
    return dict(runs=details, early_sign_count=len(combine(local[best], "early")[2]),
                early_sign_relative_likelihood=relative.tolist(),
                early_sign_grid_set_95=confidence.tolist(), selected=float(GRID[best]),
                late_signed_z_by_reserve=z.tolist(), joint_grid_set_95=common.tolist(),
                **{part: {k: stats(v, part) for k, v in variants.items()
                          if part == "late" or k != "from_early_signs"}
                   for part in ("all", "late")})


def run(root):
    groups = dict(action=BOOKINGS,
                  dwell=[(l, seed) for l, seed, enabled in RUNS if enabled],
                  reference=[(l, seed) for l, seed, enabled in RUNS if not enabled])
    return dict(home=0, slot=0, reserve_grid=GRID.tolist(),
                **{name: analyze([observe(root, l, seed) for l, seed in pairs])
                   for name, pairs in groups.items()})


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path, help="directory containing the three Dwell arms")
    print(json.dumps(run(ap.parse_args().root), indent=2, allow_nan=False))

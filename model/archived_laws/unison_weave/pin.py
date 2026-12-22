"""Estimate imprecision and the drift times pin gain from unlaunched reports."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.fft import dst
from scipy.optimize import brentq
from scipy.stats import chi2, t as student

from ..unison.round_screen import receive
from .law import BOOKINGS, HERE

ARC = [(l, seed+1+l) for l in (1, 2) for seed in (1800, 2800, 3800, 41000)]


def statistics(tape):
    """No geometry or dynamical constants. Retain sufficient sums for the pivots."""
    y = tape["rate"]
    if y.ndim != 3 or y.shape[2] != 4 or np.any(y[:, :, 3]):
        raise ValueError("need unlaunched corner reports")
    o, rate, c = (y[:, :, j] for j in range(3))
    n, corners = rate.shape
    pin_error = c[:-1]-o[1:]
    edge_error = tape["close"][:-1] - .5*(tape["lo"][1:]+tape["hi"][1:])
    def squares(x):
        return [x.size, float(np.sum(x*x))]
    w = rate[:-1].copy()
    w[np.linalg.norm(w, axis=1) == 0, 0] = 1.
    w /= np.linalg.norm(w, axis=1, keepdims=True)
    D = np.sum(w*(c[1:]-o[1:]), axis=1)
    R = np.sum(w*rate[1:], axis=1)
    # A second comparison uses both reads of each interior boundary.
    # The DST-I diagonalizes the difference of independent boundary errors.
    low = []
    count = (n-1)//16
    if count > 0:
        z = .5*(c[:-1]+o[1:])
        dz = dst(np.diff(z, axis=0), type=1, norm="ortho", axis=0)[:count]
        p = dst(rate[1:-1], type=1, norm="ortho", axis=0)[:count]
        for k, (f, r) in enumerate(zip(dz, p), start=1):
            low.append([corners, float(4*np.sin(np.pi*k/(2*(n-1)))**2),
                        float(f@f), float(f@r), float(r@r)])
    return dict(pin=squares(pin_error), edge=squares(edge_error),
                drift=[len(D), float(D.sum()), float(R.sum()), float(D@D), float(D@R), float(R@R)],
                low=low)


def precision(stat, alpha=.05):
    n, ss = stat
    if not n:
        return None
    lo, hi = 2*chi2.ppf([alpha/2, 1-alpha/2], n)/ss
    return dict(n=int(n), estimate=2*n/ss, interval=[lo, hi])


def test(stat, a):
    n, d, r, dd, dr, rr = stat
    if n < 2:
        return None
    value = d-a*r
    variance = (n*(dd-2*a*dr+a*a*rr)-value*value)/(n-1)
    if variance <= 0:
        raise ArithmeticError("degenerate projection")
    t = value/np.sqrt(variance)
    p = float(2*student.sf(abs(t), n-1))
    return dict(a=a, t=t, p=p if p else None, p_underflow=not bool(p))


def interval(stat, alpha=.05):
    """Invert every real candidate. None endpoints represent infinite bounds."""
    n, d, r, dd, dr, rr = stat
    if n < 2:
        return [[None, None]]
    u = student.ppf(1-alpha/2, n-1)**2
    scale = 1+(n-1)/u
    A, B, C = scale*r*r-n*rr, -2*scale*d*r+2*n*dr, scale*d*d-n*dd
    if A == 0:
        if B == 0:
            return [[None, None]] if C <= 0 else []
        return [[None, -C/B]] if B > 0 else [[-C/B, None]]
    disc = B*B-4*A*C
    if disc <= 0:
        if A < 0:
            return [[None, None]]
        return [[-B/(2*A), -B/(2*A)]] if disc == 0 else []
    left, right = sorted([(-B-np.sqrt(disc))/(2*A), (-B+np.sqrt(disc))/(2*A)])
    return [[left, right]] if A > 0 else [[None, left], [right, None]]


def recoil(low, s_range, a_range, alpha):
    """Outer bounds for q and |m| by projecting a simultaneous confidence set."""
    if not low or len(a_range) != 1 or None in a_range[0]:
        return None
    n, lam, ff, fr, rr = np.asarray(low).T
    count = int(n.sum())
    lo, hi = a_range[0]
    s0, s1 = s_range
    L, U = chi2.ppf([alpha/2, 1-alpha/2], count)
    def extrema(q, s):
        w = 1/(q+lam/(2*s))
        c, b, a = w@ff, w@fr, w@rr
        def f(x):
            return c+x*(x*a-2*b)
        return f(np.clip(b/a, lo, hi) if a else lo), max(f(lo), f(hi))
    def root(f):
        if f(0) <= 0:
            return 0.
        upper = 1.
        while f(upper) > 0:
            upper *= 2.
        return brentq(f, 0., upper)
    if extrema(0., s1)[1] < L:
        return dict(count=count, empty=True)
    q0 = root(lambda q: extrema(q, s0)[0]-U)
    q1 = root(lambda q: extrema(q, s1)[1]-L)
    abs_min = max(0., lo, -hi)
    m0 = max(0., q0-max(lo*lo, hi*hi)/(2*s0))*2/s1
    m1 = (q1-abs_min**2/(2*s1))*2/s0
    if m1 < m0 or q1 < q0:
        return dict(count=count, empty=True)
    return dict(count=count, a=a_range[0], s=s_range, q=[q0, q1],
                abs_pin=[np.sqrt(m0), np.sqrt(m1)],
                abs_drift=[abs_min/np.sqrt(m1) if m1 else 0.,
                           max(abs(lo), abs(hi))/np.sqrt(m0) if m0 else None])


def summarize(rows):
    def total(key):
        return np.sum([r["stats"][key] for r in rows], axis=0)
    pin, edge, stat = total("pin"), total("edge"), total("drift")
    low = [x for r in rows for x in r["stats"]["low"]]
    s = precision(pin+edge)
    result = dict(writes=sum(r["writes"] for r in rows), pin=precision(pin),
                  edge=precision(edge), pooled=s, projections=int(stat[0]),
                  ratio=stat[1]/stat[2] if stat[2] else None, interval=interval(stat))
    # Bonferroni across three pivots in this group. No independence required.
    if s:
        alpha = .05/3
        result["recoil"] = recoil(low, precision(pin+edge, alpha)["interval"],
                                  interval(stat, alpha), alpha)
    return result


def controls(rows, level):
    # Only for scoring fixed predictions after estimating all gains.
    nominal = np.sqrt(1.5)/(6 * 2**level * np.sqrt(5*np.sqrt(3)/(4*np.pi)))
    stat = np.sum([r["stats"]["drift"] for r in rows], axis=0)
    return {k:test(stat, a) for k, a in dict(registered=nominal, zero=0.,
            reversed=-nominal, other_level=nominal*(.5 if level==1 else 2.)).items()}


def load(folder, name, level, seed):
    if name == "arc":
        manifest = (folder/"manifest.json").read_bytes()
        record = json.loads(manifest)
        if (record["release"] != "20261218-unforced-v1" or record["seed"] != seed
                or record["level"] != level or not record["settled"]):
            raise ValueError("wrong Arc release")
        files = {k:v["sha256"] for k, v in record["files"].items()}
        expected = record["receipts"]
    else:
        manifest = (HERE/"manifest.json").read_bytes()
        record = json.loads(manifest)[folder.name]
        files = record["files"]
        expected = dict(zip(("first", "last"), record["receipts"], strict=True))
    for file in ("home.json", "pass.npz", "versions.npz"):
        if sha256((folder/file).read_bytes()).hexdigest() != files[file]:
            raise ValueError("wrong file " + file)
    info, tape, receipts = receive.both(seed, folder=folder)
    if (receipts != expected or info["level"] != level or "lab" in tape or
            (0 in info["final_loads"] and 2 in info["final_loads"])):
        raise ValueError("wrong delivery")
    return dict(key=folder.name, manifest_sha256=sha256(manifest).hexdigest(),
                receipts=receipts, writes=info["passes"], stats=statistics(tape))


def run(root):
    result = {}
    for law, bookings, source in [("arc", ARC, root), ("weave", BOOKINGS, HERE/"records")]:
        result[law] = {}
        for level in (1, 2):
            rows = [load(source/f"L{l}-{s}", law, l, s) for l, s in bookings if l == level]
            longest = max(rows, key=lambda r:r["writes"])
            rest = [r for r in rows if r is not longest]
            result[law][str(level)] = dict(trials=rows, all=summarize(rows),
                longest=longest["key"], without_longest=summarize(rest),
                checks=controls(rows, level), checks_without_longest=controls(rest, level))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("unforced", type=Path, help="root of the quiet Arc L1 and L2 folders")
    result = run(parser.parse_args().unforced)
    HERE.joinpath("pin.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    for law, levels in result.items():
        for level, row in levels.items():
            print(law, level, row["all"])

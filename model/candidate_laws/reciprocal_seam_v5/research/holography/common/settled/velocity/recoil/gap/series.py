"""An autonomous internal clock has a bounded response span, even at random dates."""

import argparse
import json
from math import isqrt

import numpy as np

from . import carry, date, moving as m, pair
from . import experiment as e, source, two_clocks as t
from .. import line

SEED = 202612172227
TRIALS = 2**56
OUTPUT = e.HERE / "series.json"
SIZE = 25


def draw(rng, p):
    assert np.min(p) >= 0 and np.max(p) < 1+1e-10
    return rng.binomial(2**46, np.round(p, 8), size=(TRIALS >> 46, 16)).sum(axis=0).tolist()


def survey(name, n, root, rng):
    bond, start = m.RECEIVER[name+str(n)]
    stops = range(start, start+SIZE)
    experiment = pair.hardware(name, n, root)
    mark = source.entry(name, n)
    hardware = line.run(root, {"timed": [mark]})[0] if root else None
    clock = t.readings(mark, t.hand(name, root), hardware, stops=stops)
    opening = m.sample_clock(rng, next(clock)[1])
    rows = []
    for (l, _, blocks, _, _), ((s, _), probes, _) in zip(experiment.evolve(stops), clock, strict=True):
        assert l == s
        probabilities = m.port(experiment, bond, blocks[bond])[:4, :4].ravel()
        # Comparison on the isolated starting bond. Use its local orientation.
        parked = np.linalg.matrix_power(experiment.pulse, l)
        local = m.port(experiment, 0, parked)[:4, :4].ravel()
        rows.append([m.sample_clock(rng, probes), draw(rng, probabilities), draw(rng, local)])
    order = rng.permutation(SIZE)
    return dict(opening=opening, answers=[rows[i] for i in order], labels=[stops[i] for i in order])


def run(root=None):
    rng = np.random.default_rng(SEED)
    return dict(seed=SEED, trials=TRIALS, arms={
        name+str(n): survey(name, n, root, rng)
        for name, sizes in source.SIZES.items() for n in sizes})


def certify_full(counts):
    """Integer certificate covering every input probability within 28 ppb."""
    # The numerical inverse only proposes the certificate. Verify
    # ||B P - I||_F + ||B||_F ||P - P_true||_F < 1 over the integers.
    scale = 1 << 20
    estimate, *_ = np.linalg.lstsq(counts/TRIALS, np.eye(SIZE), rcond=None)
    b = [[round(float(x)*scale) for x in row] for row in estimate]
    columns = counts.T.tolist()
    residual = sum((sum(a*x for a, x in zip(row, col, strict=True))
                    - scale*TRIALS*int(i == j))**2
                   for i, row in enumerate(b) for j, col in enumerate(columns))
    norm = sum(x*x for row in b for x in row)
    # With 400 entries the error norm is at most 20 times the radius.
    bound = (isqrt(residual)+1)*10**9+(isqrt(norm)+1)*20*28*TRIALS
    if bound >= scale*TRIALS*10**9:
        raise ValueError("Integer inverse is inconclusive.")


def rank(table):
    """Lower bound by singular values, and an independent left inverse test."""
    p = np.asarray(table)
    if p.shape != (SIZE, 16) or np.any((p < 0) | (p > TRIALS)):
        raise ValueError("Invalid clock panel.")
    x = p/TRIALS
    radius = carry.resolution(TRIALS)*np.sqrt(x.size)+1e-10
    u, s, v = np.linalg.svd(x, full_matrices=False)
    if max(np.linalg.norm((u*s)@v-x), np.linalg.norm(u.T@u-np.eye(16)),
           np.linalg.norm(v@v.T-np.eye(16))) > 1e-12:
        raise ValueError("Inaccurate singular decomposition.")
    lower = sum(s > radius)
    if lower == 16:
        if x.size != 400 or carry.resolution(TRIALS) > 28e-9:
            raise ValueError("The inverse requires a different resolution.")
        certify_full(p)
    tail = (np.linalg.norm(s[3:])-radius)/(np.linalg.norm(s)+radius)
    return dict(rank=int(lower), least=s[-1]-radius, error=radius,
                distance=tail, third=s[2], fourth=s[3])


def check(label, data, order):
    site, start = m.RECEIVER[label]
    cal = date.Calibration.open(data["opening"])
    answers = data["answers"]
    moving = rank([r[1] for r in answers])
    reference = rank([r[2] for r in answers])
    dates = [cal.decode(r[0])[:2] for r in answers]
    exp = carry.model(cal, len(order)+1, order)
    stops = [l for l, _ in dates]
    if sorted(stops) != list(range(start, start+SIZE)) or any(
            k != l*len(exp.turns) for l, k in dates):
        raise ValueError("Missing or incompatible window.")
    dt, dp = carry.uncertainty(cal)
    for l, _, blocks, _, _ in exp.evolve(stops):
        _, detected, parked = answers[stops.index(l)]
        control = np.linalg.matrix_power(exp.pulse, l)
        for row, j, block in ((detected, site, blocks[site]), (parked, 0, control)):
            target = m.port(exp, j, block)[:4, :4].ravel()
            if np.max(abs(target-np.asarray(row)/TRIALS)) > (
                    carry.resolution(TRIALS)+dt*l*len(exp.turns)+2*dp):
                raise ValueError("Missed a clock reading.")
    if stops != data["labels"]:
        raise ValueError("Wrong masked date.")
    return moving, reference


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.ldc:
        parser.error("Use a Collider checkout to generate the record.")
    if args.write:
        data = run(args.ldc)
        text = json.dumps(data, sort_keys=True, separators=(",", ":")).replace("],[", "],\n[")
        OUTPUT.write_text(text+"\n", encoding="utf-8", newline="\n")
    else:
        data = json.loads(OUTPUT.read_bytes())
        if args.ldc:
            assert run(args.ldc) == data
    for name, sizes in source.SIZES.items():
        for n in sizes:
            label = name+str(n)
            move, ref = check(label, data["arms"][label], source.entry(name, n)["order"])
            print(label, move["rank"], ref["rank"], move["least"], move["distance"],
                  ref["third"], ref["fourth"])

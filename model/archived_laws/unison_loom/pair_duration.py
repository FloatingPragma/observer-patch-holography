"""A common reception and paired hand phases with both homes free to move."""

from hashlib import sha256
import json
from math import asinh, log, pi, sinh

import numpy as np

from . import consent_clock as cc, relay_words as rw
from .remote_trips import HERE, KEYS, Visits

WITNESSES = (32, 224)


def partner_cap(phase):
    k = pi/log(3)
    return asinh(1/sinh(k*phase))/k


def test_graph(data, graph, theta, slack=0., step=.001):
    """Lower envelope over the unknown longest principal phase and its home."""
    if (graph.shape != (len(data), len(data)) or graph.diagonal().any()
            or not np.array_equal(graph, graph.T) or not np.all(data["age"] == 1)
            or len(np.unique(data["origin"])) != len(data)):
        raise ValueError("one first sign per vertex and a simple graph required")
    tight = cc.mh.TIGHT
    if not tight < theta < pi:
        raise ValueError("forecast outside comparison")
    def score(angle):
        return cc.log_factors(data, theta, cap=angle, slack=slack)
    best = (float(score(tight).sum()), None, 0., tight)
    # When the maximum exceeds theta, only its neighbors contribute.
    cuts = np.r_[np.arange(tight, theta, step), theta, pi]
    for left, right in zip(cuts[:-1], cuts[1:], strict=True):
        other = score(right)
        paired = score(partner_cap(left))
        totals = other.sum()+graph@(paired-other)
        j = int(np.argmin(totals))
        if totals[j] < best[0]:
            best = (float(totals[j]), int(data["origin"][j]), float(left), float(right))
    value, home, lo, hi = best
    return dict(log_e=value-1.e-7, edges=int(graph.sum()//2),
                least_favorable=dict(home=home, lower=lo, upper=hi))


def witnesses(fixed, distance):
    """Require bilateral silence, including both spare versions, for every home."""
    safe = fixed & (distance > 3)
    mask = (safe & safe.T)[list(WITNESSES)]
    if not mask.any(axis=0).all():
        raise ValueError("uncovered origin")
    return np.asarray(WITNESSES)[mask.argmax(axis=0)]


def graphs(distance, fixed, uniform, origins):
    def edges(mask):
        return (mask & mask.T)[np.ix_(origins, origins)]
    return dict(fixed=edges(fixed & (distance > 2)),
                spare=edges(fixed & (distance > 3)),
                uniform=edges(uniform & (distance > 2)),
                final_only=edges(distance > 2))


def digest(mask):
    return sha256(mask.astype(np.uint8).tobytes()).hexdigest()


def run():
    manifest = (HERE/"manifest.json").read_bytes().replace(b"\r\n", b"\n")
    man = json.loads(manifest)
    theta = json.loads((HERE/"modular_clock.json").read_bytes())["L1"]["best"]["phase"]
    cuts = json.loads((HERE/"relay_cuts.json").read_bytes())
    totals, runs = {}, {}
    samples = dict(all_first=[], fixed_zero=[], uniform_zero=[], uniform_any=[])
    for key in KEYS:
        info, tape, *_ = cc.packet(key)
        book = Visits(key)
        hops, distance, fixed, uniform = rw.certified(info, book, cuts[key])
        pair = witnesses(fixed, distance)
        active = man[key]["receipts"][0]["active_sha256"]
        bits = rw.meter_bits(tape)
        deliveries = [rw.compare_delivery(key, h, active, bits) for h in WITNESSES]
        controls = rw.controls(info, book, hops, distance, fixed | uniform)
        d = cc.clock_fit.observations(key, man, independent=True, stop=1)
        origins = d["origin"]
        screens = graphs(distance, fixed, uniform, origins)
        scores = {name: test_graph(d, mask, theta) for name, mask in screens.items()}
        scores["slack_01"] = test_graph(d, screens["fixed"], theta, slack=.01)
        for name, result in scores.items():
            totals[name] = totals.get(name, 0.)+result["log_e"]
        u = uniform & (distance > 3)
        samples["all_first"].append(d)
        samples["fixed_zero"].append(d[(fixed & (distance > 3))[0, origins]])
        samples["uniform_zero"].append(d[u[0, origins]])
        samples["uniform_any"].append(d[u.any(axis=0)[origins]])
        runs[key] = dict(deliveries=deliveries, controls=controls, signs=len(d),
                         meters=dict(seams=len(bits), positive=int(bits.sum()), sha256=digest(bits)),
                         assigned=[int((pair == h).sum()) for h in WITNESSES],
                         witness_sha256=digest(pair), uniform_homes=int(u.any(axis=0).sum()),
                         fixed_sha256=digest(fixed), uniform_sha256=digest(uniform),
                         scores=scores)
    central = {}
    for name, parts in samples.items():
        d = np.concatenate(parts)
        central[name] = dict(**cc.panel(d, theta), floor=cc.phase_floor(d, theta))
    return dict(manifest_sha256=sha256(manifest).hexdigest(), phase=theta, runs=runs,
                pair_totals=totals, central=central)


if __name__ == "__main__":
    result = run()
    (HERE/"pair_duration.json").write_text(
        json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(result["pair_totals"])

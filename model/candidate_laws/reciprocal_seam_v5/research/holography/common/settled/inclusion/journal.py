"""One first report from a repeated neutral return and its nested restrictions."""

import argparse
import json
from hashlib import sha256
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..scatter import load, path, phase, radii
from ..scatter import redistribution as reg

PIN = "7a470e531463073ba9f1966dbe84bf03f0bfa9f390c52a6934f9c30929ad4f26"
T = 1 << 24
DEPTH = 6
STEPS = DEPTH + 2
N = 1 << 27
SEED = 202612171447
S = reg.HALF
L = log(2000 / 1e-6)
LOG2 = log(2)
BASE = np.array([0.25, 0.25, 0.5])
close = phase.check


def source():
    data = (reg.HERE / "redistribution.json").read_bytes()
    assert sha256(data).hexdigest() == PIN
    d = json.loads(data)
    src = path.checks()
    for name in ("manifest", "extract"):
        assert src[name] == d[name]
    assert d["trials"] == N
    for name, expected in zip(reg.CELLS, ([0, 0, 0], [0.5, 0.5, 0]), strict=True):
        seq = radii.BALANCED[name]
        assert tuple(int(z) for code in d["words"][name] for z in code) == seq
        close(reg.projected(seq), expected)
    return d


def link():
    # After the measured sharp read the single can always be parked at D.
    # Generate private bits at DB and return D on each displacement.
    for j in range(8):
        at = phase.raw(path.reset(j) + path.visit(3, 0) * 2)[:, j]
        close(abs(at), phase.I[:, 0].real)
    close(abs(phase.pulse((0,))[:2, 0]) ** 2, 0.5)
    close(abs(phase.raw((0, 0))[0, 1]), 1)
    # H obtains a marker from Y after the opening. Move it to T.
    # The separate terminal transmitter can use T or U to code each bit.
    s = load.stock()
    turn = path.p.apply
    start = path.p.ket([1, 0, 0])
    ready = turn(start, (0, 1), 2, field=-2)
    close(path.p.position(ready, 1), 1)
    histories = []
    for k in range(3 * STEPS + 1):
        v = ready
        record = []
        for j in range(STEPS):
            letter = (k - 1) % 3 + 1 if 3 * j < k <= 3 * (j + 1) else 0
            for bit in (letter // 2, letter % 2):
                if not bit:
                    v = turn(v, (1, 2), 2, field=-1)
                for expected in (bit, 0):
                    v = turn(v, (0, 1), 2, field=-2)
                    hit = path.p.position(v, 0)
                    close(hit, expected)
                    record.append(round(hit))
                if not bit:
                    v = turn(v, (1, 2), 2, field=-1)
                close(path.p.position(v, 1), 1)
        histories.append("".join(map(str, record)))
    for j in range(STEPS + 1):
        assert len({h[: 4 * j] for h in histories}) == 1 + 3 * j
    return {
        "receiver": s["HY"][0],
        "success": s["HY_probability"],
        "transcripts": histories,
        "private_DB_bits": 24,
    }


def pilot(rng):
    # A and C are independent calibration launches, X is monitored.
    # The electric offset is retained by every pulse.
    v = phase.I[:, [2, 3]]
    survive = [N]
    losses = []
    for m in range(1, DEPTH + 1):
        v = phase.pulse((3,)) @ v
        close(abs(v[4]) ** 2, [0, 2.0 ** (-m)])
        v[4] = 0
        close((abs(v) ** 2).sum(axis=0), [1, 2.0 ** (-m)])
        n = int(rng.binomial(survive[-1], 0.5))
        losses.append(survive[-1] - n)
        survive.append(n)
    # A preassigned uniform rank among 105, shared by all the pilot
    # checks on one copy. Interleave two cuts from the transfer study.
    schedule = survive[1:]
    partial = []
    for m, num in ((3, 98), (2, 90)):
        # First failures at distinct m are disjoint calibration copies.
        removed = int(rng.binomial(losses[m], num / 105))
        schedule.insert(m, survive[m] - removed)
        partial.append({"m": m, "rank_below": num, "removed": removed})
    return {
        "A": [N] * STEPS,
        "C": schedule,
        "X": losses,
        "pilot_fraction": partial,
        "rank_rejections": int(rng.negative_binomial(2 * N, 105 / 128)),
    }


def clock(data):
    # Common denominator N² for the squared rates. The same centre
    # reference calibrates every visit, independently of report sorting.
    out = []
    for cell in data["clocks"]["cells"]:
        hits = [
            sum(x for x, _ in axis["first_disagreement_or_tie_only"])
            for axis in cell["axes"]
        ]
        number = sum(x * x for x in hits) - N * N
        assert number > 0
        close(sqrt(number) / N, cell["local"][1])
        out.append(number)
    return out


def cut(n, ref, cell):
    # First crossing for one fixed U=(2j+1)/(2T). Binary search uses
    # the exact squared readings, no angles or preset shell weights.
    def admitted(j):
        z = 2 * j + 1
        return (
            cell * ((2 * T - z) * N + (2 * T + z) * n) ** 2 >= ref * 16 * T * T * N * n
        )

    lo, hi = 0, T
    while lo < hi:
        mid = (lo + hi) // 2
        if admitted(mid):
            lo = mid + 1
        else:
            hi = mid
    assert (lo == 0 or admitted(lo - 1)) and (lo == T or not admitted(lo))
    return lo


def first(tickets):
    # Terminal observation contains exactly one slot and label, or wait.
    prob = np.diff(np.vstack([np.zeros(2), tickets]), axis=0) / T
    wait = 1 - prob.sum(axis=0)
    assert np.all(prob >= 0) and np.all(wait > 0)
    return np.vstack([wait, prob])


def draw(rng, offered, laws):
    # Condition on the exact recorded offered counts, before any gate.
    # Multinomial allocation bins independent 24-bit choices only once.
    allocation = np.array(
        [
            [rng.multinomial(n, laws[:, i]) for n in cell["offered"]]
            for i, cell in enumerate(offered["cells"])
        ]
    )
    for i, row in enumerate(allocation):
        assert row.sum(axis=1).tolist() == offered["cells"][i]["offered"]
    assert allocation.sum() == 2 * N
    return allocation.sum(axis=0).T


def probabilities(laws, scale):
    return (
        laws @ np.array([[x / 2, x / 2, 1 - x] for x in (0.5 + scale, 0.5 - scale)]) / 2
    )


def prefix(data, k):
    return np.r_[data[0].sum() + data[k + 1 :].sum(), data[1 : k + 1].ravel()]


def coarse(p):
    return p[0] * BASE + p[1:].reshape(-1, 3).sum(axis=0)


def kl(p, q):
    return float(p @ np.log(p / q))


def entropy_error(obs, p):
    n = 2 * N
    assert min(p) > 0
    # The 2N trials are independent stratified trials before conditioning.
    # Hoeffding for the linear part, Bernstein per bin for the KL remainder.
    lin = log(max(p) / min(p)) * sqrt(L / (2 * n))
    eps = np.sqrt(2 * p * (1 - p) * L / n) + 2 * L / (3 * n)
    assert np.all(abs(obs - p) <= eps)
    assert abs((obs - p) @ np.log(p)) <= lin
    return lin + float((eps**2 / p).sum())


def expect(data, R):
    # Independent forecast. Neither this function nor the angular
    # coordinates enter the first-report controller.
    value = 0
    for cell in data["predicted"]["cells"]:
        u = np.array([s["observed"] for s in cell["signs"]])
        r = np.linalg.norm(u)
        lo, hi = [a["inferred"] for a in cell["prices"]]
        value += (hi - lo) * reg.gap(r, R) / (4 * S) if r < R else 0
    return value * LOG2


def limits(data, t):
    # Ideal dyadic pilot and a second prediction from the common-clock
    # calibration, before reading the signed transfer counts.
    err = sqrt(L / (2 * N))
    cells = data["clocks"]["cells"]
    a, b = [e["local"] for e in cells]

    def interval(t, h):
        return max(0, (1 + t - 2 * sqrt(t) * h) / (1 - t))

    return np.array(
        [
            [interval(t + err, u) - 0.5 / T, interval(t - err, l) + 0.5 / T]
            for l, u in ((1.0, 1.0), (a[0] / b[2], a[2] / b[0]))
        ]
    )


def run():
    data = source()
    s = link()
    rng = np.random.default_rng(SEED)
    calibration = pilot(rng)
    powers = clock(data)
    tickets = np.array(
        [[cut(n, powers[0], v) for v in powers] for n in calibration["C"]]
    )
    laws = first(tickets)
    sample = [draw(rng, data["held"][name], laws) for name in ("low", "high")]
    model = [probabilities(laws, z) for z in (-S, 0, S)]
    records = []
    survival = [0.5, 0.25, 1 / 7, 0.125, 1 / 15, 1 / 16, 1 / 32, 1 / 64]
    assert len(survival) == STEPS
    for m, stop in enumerate(survival, 1):
        assert abs(stop - calibration["C"][m - 1] / N) < sqrt(L / (2 * N))
        R = (1 - stop) / (1 + stop)
        ideal = np.array([reg.gap(r, R) if r < R else 0 for r in (0, sqrt(0.5))])
        lo, ref, hi = [prefix(p, m) for p in model]
        est = [prefix(out, m) / (2 * N) for out in sample]
        bounds = limits(data, stop)
        weights = tickets[m - 1] / T
        for v in (ideal, weights):
            assert np.all(bounds[:, 0] <= v) and np.all(v <= bounds[:, 1])
        q = LOG2 * (weights[0] - weights[1]) / 2
        expected = LOG2 * (ideal[0] - ideal[1]) / 2
        slope = (reg.entropy(est[1]) - reg.entropy(est[0])) / (2 * S)
        close((reg.entropy(hi) - reg.entropy(lo)) / (2 * S), q)
        width = sum(entropy_error(o, p) for o, p in zip(est, [lo, hi], strict=True)) / (
            2 * S
        )
        assert abs(slope - q) < width
        # TV compares opposite signs. KL is against the balanced reference.
        small, big = coarse(lo), coarse(hi)
        tv_small = float(abs(big - small).sum() / 2)
        close(tv_small, S * abs(weights[0] - weights[1]))
        u = abs(hi - lo).sum() / 2
        control = first(np.tile(tickets[:, :1], (1, 2)))
        close(
            prefix(probabilities(control, -S), m), prefix(probabilities(control, S), m)
        )
        records.append(
            {
                "m": m,
                "R": R,
                "ideal_weights": ideal.tolist(),
                "activation": weights.tolist(),
                "weight_limits": bounds.tolist(),
                "slope": slope,
                "width": width,
                "calibrated_slope": q,
                "ideal_slope": expected,
                "odd_and_signs": expect(data, R),
                "TV_nested": u,
                "TV_replacement": tv_small,
                "KL_nested": kl(hi, ref),
                "KL_replacement": kl(big, coarse(ref)),
            }
        )
    assert all(
        np.all(np.diff([r[key] for r in records]) >= -1e-14)
        for key in ("KL_nested", "TV_nested")
    )
    assert all(
        np.all(np.diff([r[key] for r in records[2:]]) < 0)
        for key in ("KL_replacement", "TV_replacement")
    )

    # Terminal channel at m=8 cannot reproduce the m=3 observations in
    # the three-label replacement version, even allowing a random decoder.
    def weight_difference(k, side):
        y = records[k - 1]["weight_limits"]
        return y[0][side] - y[1][1 - side]

    tv_min = S * (weight_difference(3, 0) - weight_difference(STEPS, 1))
    assert tv_min > 0
    pilot_misses = int(rng.negative_binomial(2 * N, data["ready_probability"]))
    receive_misses = int(rng.negative_binomial(4 * N, s["success"]))
    result = {
        "seed": SEED,
        "manifest": data["manifest"],
        "extract": data["extract"],
        "redistribution": PIN,
        "counts_per_cell": N,
        "transfer": S,
        "H": s,
        "initial_X_reads": calibration,
        "squared_clock_numerators": powers,
        "admitted": tickets.tolist(),
        "polar_resolution": T,
        "draws": {"low": sample[0].tolist(), "high": sample[1].tolist()},
        "costs": {
            "pilot_stock_misses": pilot_misses,
            "HY_misses": receive_misses,
            "private_fair_checks": 4 * N * 24,
            "H_slots": 4 * N * STEPS,
        },
        "records": records,
        "TV_gap_lower": tv_min,
        "union_bound": 1e-6 + data["failure_bound_new"],
    }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = run()
    if parser.parse_args().write:
        Path(__file__).with_suffix(".json").write_text(
            json.dumps(data, indent=1) + "\n"
        )
    print(data["TV_gap_lower"])

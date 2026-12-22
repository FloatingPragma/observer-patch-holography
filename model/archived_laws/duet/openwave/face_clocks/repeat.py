"""One independent three-observer check with a separate proposal sampler."""

from copy import deepcopy
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binomtest, nbinom

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.face_clocks import compare, sample, settle
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220217
N = 131072


def repeat(arm, sign):
    """Thin only offers missing all three observers. Skip irrelevant answers."""
    rng = np.random.Generator(
        np.random.PCG64DXSM([SEED, int(arm == "far"), int(sign < 0)])
    )
    sim = settle.opening(sign, 16 if arm == "near" else 12)[0]
    sim.compare(event(sim, (0, 6), int(sign < 0)), Branch((0, 0, 0, 4)))
    tickets = []
    for op, chance in settle.SETTINGS:
        sites = sim.actors(op)
        touched = [i in sites for i in (0, 6, 15)]
        if not any(touched):
            continue
        rec = deepcopy(sim).apply(op)
        finish = sites == settle.FACE
        exit6 = rec["before"] != rec["after"]
        rotate = not exit6 and rec["outcome"] == "odd"
        if rotate:
            assert sites == (0, 6)
            pulse = law.pulse(
                int(sim.mesh.port[op.index]), (2 * op.choice - 1) * np.pi / 6
            ).conj()
        approval = 0.0
        if exit6 or rotate:
            assert 6 in sites and len(sites) == 2
            peer = next(h for h in sites if h != 6)
            approval = sim.readiness_amplitudes(sim.store_levels(peer))[0][4]
        assert (chance * 1200).denominator == 1
        tickets.extend(
            [(*touched, finish, exit6, rotate, approval)] * int(chance * 1200)
        )
    table = np.array(tickets)
    assert (table[:, :3].sum(axis=0) == 165).all()
    assert not np.any((table[:, 0] + table[:, 2] == 2) & (table[:, 1] == 0))
    p, filt = sim.readiness_amplitudes(sim.store_levels(6))
    hand = np.tile(sim.hands[6], (N, 1))

    def answer(ids):
        v = hand[ids]
        yes = rng.random(len(ids)) < abs(v) ** 2 @ p
        v *= np.array(filt)[(~yes).astype(int)]
        hand[ids] = v / np.linalg.norm(v, axis=1)[:, None]
        return yes

    active = np.arange(N)
    out = {k: np.zeros(N) for k in ("Q0", "Q6", "Q15", "C0", "C15", "B0", "B15", "F")}
    out["count"] = np.ones(N)
    out["start6"] = answer(active).astype(float)
    first = np.ones(N, bool)
    while active.size:
        values = table[rng.integers(len(table), size=len(active))]
        a, b, c, face, leave, hold = values[:, :6].astype(bool).T
        ids = active[b]
        initial = b & first[active]
        out["B0"][active[initial]] = a[initial]
        out["B15"][active[initial]] = c[initial]
        first[ids] = False
        allowed = np.zeros(len(active), bool)
        allowed[b] = answer(ids) & (rng.random(len(ids)) < values[b, 6])
        turned = active[hold & allowed]
        hand[turned] = hand[turned] @ pulse
        out["F"][active[face]] = 1
        live = ~(face | (leave & allowed))
        for key, flag in zip(
            ("Q0", "Q6", "Q15", "C0", "C15"), (a, b, c, a & b, c & b), strict=True
        ):
            out[key][active[live & flag]] += 1
        active = active[live]
    assert not first.any()
    # Only retain counts whose beginning and end both involve the observer.
    for key in ("Q0", "Q6", "Q15", "C0", "C15"):
        out[key][out["F"] == 0] = -1
    return out


def conditional(data, start):
    count = data["count"].copy()
    if start is not None:
        count *= data["start6"] == start
    hit = count * data["F"]
    length = int(hit @ (1 + data["Q6"]))
    x, y = [int(hit @ (data["Q" + j] - data["C" + j])) for j in ("0", "15")]
    b, c = data["B0"], data["B15"]
    unique = int(count @ (b != c))
    only0 = int(count @ ((b == 1) & (c == 0)))
    return dict(
        span=length,
        extra0=x,
        extra15=y,
        extra0_lower=float(nbinom.cdf(x, length, 165 / 250)),
        extra0_upper=float(nbinom.sf(x - 1, length, 165 / 250)),
        split_p=float(binomtest(x, x + y).pvalue),
        first0=only0,
        first15=unique - only0,
        first_p=float(binomtest(only0, unique).pvalue),
    )


def analyze(samples):
    cycles = {}
    checks = {}
    for arm in ("near", "far"):
        a, b = samples[arm, 1], samples[arm, -1]
        cycles[arm] = compare.cycle(a, b)
        checks[arm] = [conditional(a, 1), conditional(a, 0), conditional(b, None)]
    weights = np.array([item["log_se"] ** -2 for item in cycles.values()])
    p = [item["product"] for item in cycles.values()]
    val = np.exp(np.average(np.log(p), weights=weights))
    band = val * np.exp(np.array([-1.96, 1.96]) / np.sqrt(weights.sum()))
    groups = [item for cohort in checks.values() for item in cohort]
    x, y, length = [
        sum(item[k] for item in groups) for k in ("extra0", "extra15", "span")
    ]
    return dict(
        cycles=cycles,
        checks=checks,
        pooled=float(val),
        interval95=band.tolist(),
        extras=dict(
            count0=x,
            count15=y,
            span=length,
            expected=length * 85 / 165,
            upper0=float(nbinom.sf(x - 1, length, 165 / 250)),
            split_p=float(binomtest(x, x + y).pvalue),
        ),
    )


def collect(rows):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    draws = {(a, s): compare.panel(rows, a, s) for a, s in sample.PANELS}
    first = analyze(draws)
    assert same(first["cycles"], json.loads(compare.OUT.read_text())["cycles"])
    second = analyze({(a, s): repeat(a, s) for a, s in sample.PANELS})
    return dict(seed=SEED, per_panel=N, first=first, second=second)


def verify(rows):
    data = collect(rows)
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    hist = sample.verify()
    if sys.argv[1:] == ["--write"]:
        data = collect(hist)
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify(hist)
    for name in ("first", "second"):
        info = data[name]
        print(
            name,
            info["pooled"],
            info["interval95"],
            [r["product"] for r in info["cycles"].values()],
        )

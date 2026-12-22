"""Direct two-way signalling, independent local pulse clock and passive controls."""

import json
import numpy as np
from . import pulse
from ..chime import memory, ticks

ROOT = pulse.ROOT
STARTS = (14, 24)
STEPS = (2, 3)
REPS = 32
THRESHOLD = 370
SEED = 184775


def settings(log, repeat=False):
    patch = pulse.chart(log)
    C = patch[0, 0]
    peers = [patch[(0, d) if repeat else (d, 0)] for d in STEPS]
    return C, peers


def weight(log, c):
    K = pulse.matrix(log)
    w = np.zeros(K.shape[0])
    w[c] = 1
    for _ in range(4):
        w -= K @ w / 8
    return w + 4 * (K @ w) / 8


def fire(trace):
    high = np.abs(trace) > THRESHOLD
    first = high.argmax(axis=0)
    return np.where(high.any(axis=0), first, -1)


def acquire(log, repeat=False):
    rng = np.random.default_rng(SEED + int(repeat))
    K = pulse.matrix(log)
    c, peers = settings(log, repeat)
    starts = (15, 22) if repeat else STARTS
    jobs = np.array([(t, v) for v in peers for t in starts for _ in range(REPS)])
    count = len(jobs)
    group = np.arange(count)
    x, p = pulse.release(log, rng, 4 * count)
    signs = rng.choice([-1, 1], size=count)
    h = memory.H
    hold = np.zeros(count, bool)
    clock = ticks.Receipts(log)
    for _ in range(memory.settings(log["level"])[1]):
        clock.close()
    clock.first()
    w = weight(log, c)
    mask = np.flatnonzero(w)
    center = []
    trigger = []
    timer = []
    for t in range(pulse.LAG + 1):
        if t:
            p -= h / 2 * (K @ x)
            x += h * p
            p -= h / 2 * (K @ x)
            clock.close()
        y = x + rng.normal(size=x.shape) / np.sqrt(2)
        center.append(y[c, : 3 * count].reshape(3, count).copy())
        timer.append(y[mask, 3 * count :])
        answer = y[jobs[:, 1], group]
        trigger.append(answer)
        p += rng.normal(size=p.shape) / np.sqrt(2)
        if t == 0:
            p[c, 3 * count :] += pulse.KICK * signs
        p[c, : 3 * count] += pulse.KICK * np.tile(signs * (t == jobs[:, 0]), 3)
        send = (t > jobs[:, 0]) & ~hold & (abs(answer) > THRESHOLD)
        p[jobs[send, 1], group[send]] += pulse.KICK * np.sign(answer[send])
        hold |= send
    return dict(
        source_hash=log["records_sha256"],
        seed=SEED + int(repeat),
        signs=signs,
        jobs=jobs,
        center=center,
        timer=timer,
        mask=mask,
        trigger=trigger,
        **clock.packet(),
    )


def analyze(log, raw, repeat=False):
    c, peers = settings(log, repeat)
    starts = (15, 22) if repeat else STARTS
    if str(raw["source_hash"]) != log["records_sha256"]:
        raise ValueError("incorrect load")
    receipt = ticks.verify(
        raw, memory.settings(log["level"])[1], pulse.LAG, len(log["faces"])
    )
    jobs = raw["jobs"]
    if jobs.tolist() != [[t, v] for v in peers for t in starts for _ in range(REPS)]:
        raise ValueError("job mismatch")
    w = weight(log, c)
    if not np.array_equal(np.flatnonzero(w), raw["mask"]):
        raise ValueError("wrong aperture")
    signs = raw["signs"]
    clock = np.einsum("tij,i->tj", raw["timer"], w[raw["mask"]]) * signs / pulse.KICK
    acc = np.cumsum(
        np.vstack([np.zeros_like(signs), (clock[1:] + clock[:-1]) / 2]), axis=0
    )
    # Compare with the lattice prediction on these exact intervals. Also
    # subtract the zero-count baseline as a second, lower-variance estimator.
    impulse = pulse.analytic(log, c, pulse.LAG) @ w
    predicted = np.cumsum(np.r_[0.0, (impulse[:-1] + impulse[1:]) / 2])
    trig = raw["trigger"]
    active, off, blank = raw["center"].transpose(1, 0, 2)
    after = np.arange(len(active))[:, None] > jobs[:, 0]
    a = fire(after * trig)
    b = fire(after * (active - off))
    silent = fire(after * (blank - off))
    col = np.arange(len(jobs))
    good = (
        (a > 0)
        & (b > a)
        & (np.sign(trig[a, col]) == signs)
        & (np.sign((active - off)[b, col]) == signs)
    )
    # All rows count, including errors. No log or ratios from an incomplete pair.
    rows = []
    for v in peers:
        cases = []
        for t in starts:
            group = (jobs[:, 1] == v) & (jobs[:, 0] == t)
            info = dict(
                launch=t,
                matched=int(good[group].sum()),
                passive=int((silent[group] >= 0).sum()),
                relay_counts=a[group].tolist(),
                return_counts=b[group].tolist(),
            )
            if np.all(good[group]):
                duration = acc[b[group], col[group]] - acc[t, group]
                centered = duration - (b[group] - t) * clock[0, group]
                info.update(
                    baseline_removed=float(centered.mean()),
                    baseline_se=float(centered.std(ddof=1) / np.sqrt(REPS)),
                    finite_prediction=float(
                        (predicted[b[group]] - predicted[t]).mean()
                    ),
                    tick_integral=float(duration.mean()),
                    se=float(duration.std(ddof=1) / np.sqrt(REPS)),
                    logarithmic=float(np.log(b[group] / t).mean()),
                    constant=float((b[group] - t).mean()),
                )
            cases.append(info)
        row = dict(destination=v, flights=cases)
        if all("se" in case for case in cases):
            first, last = cases
            ratio = first["tick_integral"] / last["tick_integral"]
            row.update(
                ratio=ratio,
                baseline_ratio=first["baseline_removed"] / last["baseline_removed"],
                baseline_se=first["baseline_removed"]
                / last["baseline_removed"]
                * np.sqrt(
                    sum((i["baseline_se"] / i["baseline_removed"]) ** 2 for i in cases)
                ),
                finite_prediction=first["finite_prediction"]
                / last["finite_prediction"],
                se=ratio
                * np.sqrt(sum((i["se"] / i["tick_integral"]) ** 2 for i in cases)),
                dilation=first["logarithmic"] / last["logarithmic"],
                flat=first["constant"] / last["constant"],
            )
        rows.append(row)
    return dict(
        sender=c,
        clock=receipt,
        settings=rows,
        threshold=THRESHOLD,
        groups=len(jobs),
        correct=int(good.sum()),
        false_alarms=int((silent >= 0).sum()),
    )


def audit(repeat=False):
    log = json.loads((ROOT / "home.json").read_text())
    with np.load(ROOT / ("repeat.npz" if repeat else "relay.npz")) as raw:
        return analyze(log, dict(raw), repeat)


if __name__ == "__main__":
    log = json.loads((ROOT / "home.json").read_text())
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeat", action="store_true")
    flag = parser.parse_args().repeat
    np.savez_compressed(
        ROOT / ("repeat.npz" if flag else "relay.npz"), **acquire(log, flag)
    )
    report = audit(flag)
    print(report["correct"], report["false_alarms"])
    for row in report["settings"]:
        print({k: v for k, v in row.items() if k != "flights"})

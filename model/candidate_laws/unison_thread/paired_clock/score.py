"""Conservative conditional likelihood screens for both clocks and the duration model."""

from pathlib import Path
from math import log
import sys
import json
import numpy as np

from . import forecast as f, receipt, settle as s
from ..ranging.contrast import phase_bound

HERE = s.HERE
CUT = log(3200)
OMEGA = np.pi / 6
RATIO = (3 + np.sqrt(5)) / 2
PAD = f.PAD


def extract(root, target):
    results = dict(lock=s.digest(f.VIEW / "lock.json"), signs={})
    if s.digest(root / "manifest.json") != s.digest(f.VIEW / "manifest.json"):
        raise ValueError("wrong archive")
    for key in s.BOOK:
        info, tape, answers = receipt.delivery(key, root, reveal=True)
        rows, _ = f.load(key)
        actual, _, _ = receipt.observe(key, info, tape)
        np.testing.assert_array_equal(rows, actual)
        signs = answers[rows[:, 5] - 1, rows[:, 3]]
        if np.any(abs(signs) != 1):
            raise ValueError("missing answer")
        results["signs"][key] = "".join("+" if x == 1 else "-" for x in signs)
    target.write_text(json.dumps(results, indent=1) + "\n")


def load(key):
    data = json.loads((HERE / "signs.json").read_bytes())
    if s.digest(f.VIEW / "lock.json") != data["lock"]:
        raise ValueError("changed predictions")
    rows, c = f.load(key)
    signs = data["signs"][key]
    if len(signs) != len(rows) or set(signs) - {"+", "-"}:
        raise ValueError("wrong sign list")
    return rows, c, np.array([1 if x == "+" else -1 for x in signs])


def parts(c, n, rate):
    arm = c[:, :-1] @ np.exp(-1j * OMEGA * rate * np.arange(f.MAX + 1))
    return np.column_stack((arm, c[:, -1] * np.exp(-1j * OMEGA * rate * n * RATIO)))


def point(c, n, sign, rate=1.0):
    p = abs(parts(c, n, rate).sum(axis=1)) ** 2
    observed = np.where(sign == 1, p, 1 - p)
    if min(observed) <= PAD or max(observed) > 1 + PAD:
        raise ValueError("unresolved nominal likelihood")
    return p, float(np.log(observed - PAD).sum() - 1e-8)


def upper(c, n, sign, limit, steps, *, duration=False):
    """Uniform upper bounds on every closed cell including the two endpoints."""
    centers = (np.arange(steps) + 0.5) * limit / steps
    half = limit / (2 * steps)
    answer = np.zeros(steps)
    mid = np.zeros(steps)
    for d in np.unique(n):
        use = np.flatnonzero(n == d)
        freq = OMEGA * np.r_[np.arange(d + 1), RATIO * d] / (d if duration else 1)
        # Centre the frequencies. A common rotation leaves probabilities invariant.
        freq -= freq[-1] / 2
        basis = np.exp(-1j * freq[:, None] * centers)
        for section in np.array_split(use, 1 + len(use) // 128):
            if not len(section):
                continue
            coeff = c[section][:, np.r_[0 : d + 1, f.MAX + 1]]
            if np.max(abs(c[section, d + 1 : -1]), initial=0) > 1e-12:
                raise ValueError("degree mismatch")
            amp = coeff @ basis
            first = (coeff * (-1j * freq)) @ basis
            curvature = (abs(coeff) @ abs(freq)) ** 2 + abs(coeff).sum(1) * (
                abs(coeff) @ (freq**2)
            )
            p = abs(amp) ** 2
            dp = 2 * abs((first * amp.conj()).real)
            raw = np.where(sign[section, None] == 1, p, 1 - p)
            cap = raw + PAD + half * dp + half**2 * curvature[:, None]
            answer += np.log(np.minimum(cap, 1.0)).sum(0)
            mid += np.log(np.maximum(raw, 1e-300)).sum(0)
    return answer + 1e-8, mid


def intervals(like, nominal, limit):
    mask = nominal - like <= CUT
    starts = np.flatnonzero(mask & ~np.r_[False, mask[:-1]])
    ends = np.flatnonzero(mask & ~np.r_[mask[1:], False]) + 1
    return (np.column_stack((starts, ends)) * limit / len(like)).tolist()


def tail(p, n):
    # Diagnostic only. Conditional Poisson-binomial count tail, including ties.
    v = np.ones(1)
    for x in p:
        v = np.convolve(v, [1 - x, x])
    return float(min(1, 2 * min(v[: n + 1].sum(), v[n:].sum())))


def panel(rows, c, sign):
    n = rows[:, 5] - rows[:, 4]
    p, nominal = point(c, n, sign)
    bound, mid = upper(c, n, sign, 2, 4000)
    phases = {}
    for rate in (0.0, 0.8):
        z = parts(c, n, rate)
        _, maximum = phase_bound(z, sign)
        phases[str(rate)] = nominal - maximum
    count = int((sign == 1).sum())
    return dict(
        total=len(rows),
        positive=count,
        expect=float(p.sum()),
        count_tail=tail(p, count),
        rate=intervals(bound, nominal, 2),
        best_center=float((mid.argmax() + 0.5) / 2000),
        phase_log=phases,
    )


def common(rows, c, sign):
    n = rows[:, 5] - rows[:, 4]
    details = {}
    total = 0.0
    for wait in (1, 3, 5, 8):
        predicted = 2 * (wait + 4)
        mask = rows[:, 7] == wait
        _, nom = point(c[mask], n[mask], sign[mask])
        u, m = upper(c[mask], n[mask], sign[mask], predicted, 4000, duration=True)
        total += nom - u.max()
        details[str(wait)] = dict(
            best_center=float((m.argmax() + 0.5) * predicted / 4000),
            log_lower=float(nom - u.max()),
            upper_slack=float(u.max() - m.max()),
        )
    return dict(log_lower=float(total), by_wait=details)


def report():
    stats = {}
    for key in s.BOOK:
        rows, c, sign = load(key)
        data = {}
        for role, name in enumerate(("A", "M")):
            args = tuple(x[rows[:, 0] == role] for x in (rows, c, sign))
            data[name] = panel(*args)
            if not role:
                data["common_duration"] = common(*args)
        a, b = data["A"]["rate"], data["M"]["rate"]
        if a and b and a[0][0] > 0:
            data["relative_M_to_A"] = [b[0][0] / a[-1][1], b[-1][1] / a[0][0]]
        stats[key] = data
    return dict(answers=s.digest(HERE / "signs.json"), cut=CUT, panels=stats)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        extract(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), allow_nan=False, indent=1))

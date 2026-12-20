"""Read the transfer words, two opening meters and two signs in each sealed trial."""

import json
from math import asin, exp, pi, sin, sqrt
import numpy as np
from ..unison_reply import front, packet
from . import cross, predict


def clock_rate(bracket, w, error):
    scale = sqrt(w * (1 - w)) / 4
    lo, hi = bracket

    def rate(p):
        return 1 + (6 / pi) * asin((3 / 8 - p) / scale)

    return [rate(hi + error), rate(lo - error)]


def limits(brackets, w, error):
    rates = {q: clock_rate(b, w, error) for q, b in brackets.items()}
    even = [(rates[-1][i] + rates[1][i]) / 2 - rates[0][1 - i] for i in (0, 1)]
    return dict(probability_allowance=error, by_source=rates, even=even)


def products(table):
    return float(table.trace() * 2 - 1)


def gains(arm):
    i, t, h = arm
    mesh = front.field.layout(i)
    if tuple(mesh.pair[2]) != (2, 3):
        raise ValueError("seam address")
    return front._gains(mesh, front._words(i), t["lab"])


def prepare():
    """Calibrate once on a prior delivery, excluding its hand results."""
    bank, w, ref = cross.calibration()
    info, t, _ = ref
    mesh = front.field.layout(info)
    link = front.field.pulses(
        predict.ports.H[mesh.port], (t["lo"][0] - t["hi"][0]) / sqrt(12)
    )
    _, force = front.field.loops_and_gradient(mesh, link)
    offset = -float(front.field.H * force[2, :3, :3].trace().imag)
    return bank, w, ref, gains(ref), predict.directions(ref), offset


def compare(arm, q, cal):
    bank, _, ref, base, basis, _ = cal
    i, t, h = arm
    expected = list(ref[0]["initial_loads"])
    expected[2:4] = [1 - q, 1 + q]
    if i["initial_loads"] != expected or i["ballots"] != ref[0]["ballots"]:
        raise ValueError("opening")
    current = gains(arm)
    known = base.copy()
    known[0, 2] = q
    if not (
        np.array_equal(current, known)
        and current[1, 2] == 1
        and np.array_equal(t["lab"], ref[1]["lab"])
    ):
        raise ValueError("gain or appointment")
    # Validates both ends of every word, live trajectories, sole meeting and
    # destination reads. No sign or current-run detector draw in the forecast.
    dirs = predict.directions((i, t, None))
    for site in (12, 3):
        expected = basis[site]
        if site == 3:
            expected = expected * np.exp(1j * q * np.array([1 / 9, -1 / 6]))
        if not np.allclose(dirs[site], expected, rtol=0, atol=2e-12):
            raise ValueError("changed path")
        if abs(h[1, site]) != 1 or not np.allclose(
            t["view"][1, site], bank[site], rtol=0, atol=1e-12
        ):
            raise ValueError("missing read or changed detector")
    p = predict.joint(dirs, bank)
    if (
        abs(p[:, 0].sum() - 3 / 8) > 1e-12
        or abs(products(p) + sin(5 * q / 18) / sqrt(2)) > 1e-12
    ):
        raise ValueError("analytic prediction")
    m = float((t["lo"][1, 2] + t["hi"][1, 2]) / 2)
    return m / 6 + 1 / 12, int(h[1, 12]), int(h[1, 3])


def work_phase(b):
    return sin(5 * b / 3) / sqrt(2)


def report():
    cal = prepare()
    _, w, _, _, _, offset = cal
    work = {q: [] for q in cross.POLARITIES}
    counts = {q: np.zeros((2, 2), int) for q in work}
    brackets = {q: [0.0, 1.0] for q in work}
    for q, k, u, arm in cross.load():
        v, a, b = compare(arm, q, cal)
        if k < cross.N:
            if u is not None:
                raise ValueError("probe in ordinary sample")
            counts[q][int(a < 0), int(b < 0)] += 1
            work[q].append(v)
        else:
            if u != sum(brackets[q]) / 2 or np.flatnonzero(arm[2][1])[2] != 3:
                raise ValueError("wrong threshold probe")
            brackets[q][int(b < 0)] = u
    groups = {}
    intercept = offset / 6 + 1 / 12
    se = sqrt(3 / cross.N) / 6
    for q, table in counts.items():
        if table.sum() != cross.N:
            raise ValueError("sample size")
        mean = float(np.mean(work[q]))
        corr = products(table / cross.N)
        groups[q] = dict(
            counts=table.tolist(),
            clock_bracket=brackets[q],
            p_b_plus=float(table[:, 0].sum() / cross.N),
            work_mean=mean,
            work_se=se,
            work_target=intercept + q / 6,
            empirical_work_se=float(np.std(work[q], ddof=1) / sqrt(cross.N)),
            ab=corr,
            ab_se=sqrt((1 - corr**2) / (cross.N - 1)),
            ab_target=-work_phase(q / 6),
        )
    slope = (groups[1]["work_mean"] - groups[-1]["work_mean"]) / 2
    err = se / sqrt(2)
    band = [slope - 3 * err, slope + 3 * err]
    z = (groups[-1]["ab"] - groups[1]["ab"]) / 2
    zse = sqrt(sum(groups[q]["ab_se"] ** 2 for q in (-1, 1))) / 2
    return dict(
        receipt=packet.digest(cross.BOOK),
        settlements=3 * (cross.N + cross.STEPS),
        groups=groups,
        work=dict(
            slope=slope, se=err, three_se=band, target=1 / 6, neutral_target=intercept
        ),
        phase=dict(
            odd=z,
            se=zse,
            upper_tail=exp(-cross.N * max(0, z) ** 2),
            target=work_phase(1 / 6),
            from_work=work_phase(slope),
            from_work_three_se=[work_phase(x) for x in band],
        ),
        clock=dict(
            w=w,
            nominal=3 / 8,
            no_second_turn=3 / 8 + sqrt(w * (1 - w)) / 8,
            limits=[limits(brackets, w, e) for e in (1e-9, 0.001)],
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=1))

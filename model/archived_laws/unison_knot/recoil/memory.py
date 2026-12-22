"""Compare all active sign and transfer records, and separately the field meters."""

import json
import numpy as np
from ...unison_reply import packet, front
from .. import cross, cross_read, predict, payment
from . import paired, read


def work(m, c, f):
    """Second-write estimates in the source-first and midpoint conventions."""
    first = f * (2 * m + f) / 12
    mid = f * (m + c) / 12
    return np.array([first[2], first.sum(), mid[2], mid.sum()])


def measured(arm):
    _, t, _ = arm
    return work((t["lo"][1] + t["hi"][1]) / 2, t["close"][1], cross_read.gains(arm)[1])


def model(arm):
    """Read only first opening differences and gain words. Withhold all closes."""
    i, t, _ = arm
    m = front.field.layout(i)
    link = front.field.pulses(
        read.ports.H[m.port], (t["lo"][0] - t["hi"][0]) / np.sqrt(12)
    )
    electric = np.zeros_like(link)
    G = np.eye(5) - np.outer(read.AXIS, read.AXIS.conj())
    G[3:, 3:] = np.eye(2) * (3 + np.sqrt(5)) / 2
    costs = []
    for f in cross_read.gains(arm):
        for operator in (link, electric):
            np.testing.assert_allclose(G @ operator, operator @ G, rtol=0, atol=5e-12)
        traces, force = front.field.loops_and_gradient(m, link)
        kinetic = np.vdot(electric, electric).real / 10
        potential = 1.2 * np.sum(1 - traces[:, [0, 2]].sum(1) / 5)
        costs.append(float(kinetic + potential))
        first = electric[:, :3, :3].trace(axis1=1, axis2=2).imag
        electric = electric + f[:, None, None] * front.field.Y - front.field.H * force
        close = electric[:, :3, :3].trace(axis1=1, axis2=2).imag
        link = link @ front.field.drift(electric)
    traces, _ = front.field.loops_and_gradient(m, link)
    final = np.vdot(electric, electric).real / 10 + 1.2 * np.sum(
        1 - traces[:, [0, 2]].sum(1) / 5
    )
    return work(first, close, f), float(final - costs[-1])


def check(arm, reference, j, control):
    i, t, h = arm
    if i != reference[0] or not np.array_equal(t["lab"], reference[1]["lab"]):
        raise ValueError("selected path changed")
    exp = np.sign(reference[1]["lo"] - reference[1]["hi"]) * 2 * np.pi
    exp[0, 3] -= j * np.pi / 6
    np.testing.assert_allclose(
        (t["lo"] - t["hi"]) / np.sqrt(12), exp, atol=2e-12, rtol=0
    )
    for tick, site in zip(*np.nonzero(h), strict=True):
        ray = read.PAIRED.get(site, read.AXIS) if tick == 1 and control else read.AXIS
        np.testing.assert_allclose(t["view"][tick, site], ray, atol=2e-12, rtol=0)
    basis = predict.directions(arm)
    payment.passage(arm)
    if not control:
        tab = predict.joint(basis, {12: read.AXIS, 3: read.AXIS})
        marginal = np.array([read.AXIAL, 1 - read.AXIAL])
        np.testing.assert_allclose(
            tab, np.outer(marginal, marginal), rtol=0, atol=2e-12
        )


def old_bit():
    """Check if even the pooled earlier active records identify the phase at 8."""
    a = ((q, k, arm) for q, k, u, arm in cross.load() if q and u is None)
    b = cross.load(reverse=True)
    same = total = 0
    for (q, k, (i, t, h)), (other, n, probe, (j, s, g)) in zip(a, b, strict=True):
        if (q, k, None) != (other, n, probe):
            raise ValueError("unpaired")
        # Check even all contact words and analogue readings through close two.
        match = (
            i == j
            and s.keys() == t.keys()
            and all(np.array_equal(t[x], s[x]) for x in t)
            and np.array_equal(h[0], g[0])
        )
        same += int(match)
        total += 1
    return dict(total=total, same=same)


def report():
    reference = cross.calibration()[-1]
    rows = iter(paired.load())
    result = [
        dict(
            total=0,
            same_active=0,
            same_terminal=0,
            same_both=0,
            active_changes=np.zeros((2, 20), int),
            terminal_changes=np.zeros(20, int),
        )
        for _ in range(2)
    ]
    gaps = []
    predicted = []
    whole = []
    for k in range(1000, 1096):
        axial = {}
        for control, stats in enumerate(result):
            arms = []
            ends = []
            for j in (-1, 1):
                sign, index, flag, arm, end = next(rows)
                if (j, k, control) != (sign, index, flag):
                    raise ValueError("order")
                check(arm, reference, j, control)
                if control:
                    _, t, h = arm
                    _, s, g = axial[j]
                    if any(
                        not np.array_equal(t[x], s[x]) for x in t if x != "view"
                    ) or not np.array_equal(h[0], g[0]):
                        raise ValueError("control leakage")
                else:
                    axial[j] = arm
                arms.append(arm)
                ends.append(end)
            low, high = arms
            if low[0] != high[0] or any(
                not np.array_equal(low[1][key], high[1][key]) for key in ("view", "lab")
            ):
                raise ValueError("different appointment, detector or word")
            changes = low[2] != high[2]
            terminal = ends[0] != ends[1]
            stats["total"] += 1
            stats["same_active"] += int(not changes.any())
            stats["same_terminal"] += int(not terminal.any())
            stats["same_both"] += int(not terminal.any() and not changes.any())
            stats["active_changes"] += changes
            stats["terminal_changes"] += terminal
            if not control:
                gaps.append(measured(high) - measured(low))
                (lo, low_change), (hi, high_change) = map(model, arms)
                predicted.append(hi - lo)
                whole.append(high_change - low_change)
    if next(rows, None) is not None:
        raise ValueError("additional record")
    for stats in result:
        for key in ("active_changes", "terminal_changes"):
            stats[key] = stats[key].tolist()
    return dict(
        receipt=packet.digest(paired.BOOK),
        axial=result[0],
        control=result[1],
        measures=["first_2_3", "first_all", "midpoint_2_3", "midpoint_all"],
        min_gap=np.min(gaps, axis=0).tolist(),
        max_gap=np.max(gaps, axis=0).tolist(),
        predicted=np.mean(predicted, axis=0).tolist(),
        error=float(np.max(np.abs(np.asarray(gaps) - predicted))),
        inferred_change_K_plus_V=[min(whole), max(whole)],
        historical_phase=old_bit(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=1))

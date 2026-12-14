"""One forty-visit release, with every earlier colour result retained."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from . import live_echo as live, shared_relays as shared

OUT = Path(__file__).with_suffix(".json")
ECHO = ((0, 2), (2, 0), (3, 1), (1, 3), (2, 4), (4, 2))
DIRECT = ((4, 3), (0, 1), (1, 0), (3, 4), (1, 2), (3, 2), (2, 3), (2, 1))
UNIT = 10**10


def plan():
    yield from ((7 * k, i, j) for k, (i, j) in enumerate(ECHO))
    yield from ((7 * (k // 2) + 5 + k % 2, i, j) for k, (i, j) in enumerate(DIRECT))


def script():
    assert set(ECHO) == set(live.PAIRS)
    assert set(DIRECT) == {
        (i, j) for i in range(5) for j in range(5) if abs(i - j) == 1
    }
    end, reader = 0, None
    for t, i, j in sorted(plan()):
        assert t >= end and (t > end or i != reader)
        assert t % 2 == (i - (i > j)) % 2
        direct = abs(i - j) == 1
        end, reader = (t + 1, j) if direct else (t + 5, i)
        yield t, i, j, end
    assert end == 40


def partial(rho, i):
    return sum(rho[np.ix_(a, a)] for a in live.ROWS[i])


def replace(i, rest, tag):
    order = np.argsort(live.ROWS[i].ravel())
    return np.kron(tag, rest)[np.ix_(order, order)]


def advance(rho, t):
    for k in (t % 2, t % 2 + 2):
        swap = live.SWAPS[k]
        rho = rho + 1j * rho[swap]
        rho = (rho - 1j * rho[:, swap]) / 2
    return rho


def question(rest, t, i, j, n):
    """Mix the fair launch bit, keep the tag dependence for the projection."""
    hit = np.zeros((243, 243), complex)
    miss = np.zeros_like(hit)
    for x in live.v.settings():
        r = replace(i, rest, (x + live.v.MIXED) / 2)
        for k in range(t, t + n):
            r = advance(r, k)
        p = replace(j, live.EYE, x)
        left = p @ r
        yes = left @ p
        hit += yes / 12
        miss += (r - left - left.conj().T + yes) / 12
    return hit, miss


def terminal(rho, i):
    """The sender tests for Y even when no hit was recorded at the far end."""
    return (rho + replace(i, partial(rho, i), live.v.MIXED)) / 2


def compare(rest, t, i, j):
    """All trials per setting. Prove the bound anew on the entire input space."""
    unit = live.UNIT
    f = live.tag(i, j, live.EYE, [t % 2, 1 - t % 2])
    assert np.array_equal((f - 48 * live.EYE) @ (f - 192 * live.EYE), np.zeros_like(f))
    m, b = live.roundtrip(i, j, 1, True)
    live.psd(m - (unit // 384) * live.EYE)
    u = np.trace(rest @ f).real / (36 * 16)
    v = np.trace(rest @ b).real / unit
    w = np.trace(rest @ m).real / unit
    assert w >= 1 / 384 - 1e-12
    rates = np.array([[1 / 9, 1 / 9 + v], [1 / 9 + u / 3, 1 / 9 + u / 3 + v + w]])
    return np.rint(UNIT * rates).astype(int).tolist()


def run(rho):
    current = 0
    results = []
    for t, i, j, end in script():
        for k in range(current, t):
            rho = advance(rho, k)
        rest = partial(rho, i)
        if end == t + 1:
            assert np.array_equal(live.tag(i, j, live.EYE, [t % 2]), 48 * live.EYE)
            yes, no = question(rest, t, i, j, 1)
            assert abs(np.trace(yes) - 0.5) < 1e-12
            rho = yes + no
        else:
            results.append(compare(rest, t, i, j))
            yes, no = question(rest, t, i, j, 2)
            # Wait for one visit in both branches. On a miss, leave the path live.
            yes, no = advance(yes, t + 2), advance(no, t + 2)
            match, other = question(partial(yes, j), t + 3, j, i, 2)
            rho = match + other + terminal(advance(advance(no, t + 3), t + 4), i)
            assert abs(np.trace(match) - np.mean(results[-1]) / UNIT) < 1 / UNIT
        assert abs(np.trace(rho) - 1) < 1e-12
        current = end
    return results


def read():
    chart = shared.preparation(4)
    assert all(chart["bridges"]) and shared.check_actions(chart, 0, 5) == 243
    names = chart["holders"]
    protocol = []
    for t, i, j, end in script():
        row = dict(launch=t, sender=names[i], receiver=names[j], end=end)
        if end == t + 5:
            row.update(hit=t + 2, reply=t + 3)
        protocol.append(row)
    (reference, uniform, _), _ = live.refs.model()
    return dict(
        release=shared.source.RELEASE,
        seed=shared.source.SEED,
        chart=chart,
        reference_sha256=shared.source.digest(live.refs.OUT),
        visits=40,
        protocol=protocol,
        direct_blank_tag=["1/3", "2/3"],
        guaranteed_echo_contrast=str(Fraction(3456, live.UNIT)),
        denominator=UNIT,
        joint_rates=dict(reference=run(reference), uniform=run(uniform)),
        measured_proper_times=None,
        measured_extra_delay=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))

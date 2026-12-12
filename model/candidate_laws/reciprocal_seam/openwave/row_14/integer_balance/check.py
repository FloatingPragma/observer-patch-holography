"""Integer circulation, transfer and leg subtraction on a single rank aperture."""

from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path

import numpy as np

from ....electric import CHARGE_THIRDS as Q, swap_term
from ..rank_motion import apparatus as app
from ..rank_motion.certify import difference, scaled
from ..rank_motion.travel import STEP, folded, profile
from ..return_threshold.pulses import banks
from ..triple_balance.measure import contract

HERE = Path(__file__).resolve().parent
OUT = HERE / "receipt.json"
SLOTS = (1, 3, 3, 1)
B = ((1, 0, 0, -1), (-1, -1, -2, -2))
LEG = 10
EDGES = tuple((i, (i + 1) % 10) for i in range(10)) + ((0, LEG),)


def fields(word, b):
    ring = list(accumulate(Q[i] for i in word[:10]))
    assert ring[-1] == -Q[word[LEG]]
    return [b + f for f in ring] + [ring[-1]]


@lru_cache(None)
def write(x, y, f):
    step = swap_term(x, y, f)
    assert step.amplitude == 1 and step.collar is None
    return step.left, step.right, step.flux


def run(word, f, route):
    m, f = list(word), list(f)
    for edge in route:
        i, j = EDGES[edge]
        m[i], m[j], f[edge] = write(m[i], m[j], f[edge])
    return tuple(m), f


def transpose(path):
    return path + path[-2::-1]


def turn(word):
    h = word.index(0)
    c = next(i for i, x in enumerate(word) if Q[x] == 1)
    cycle = list(range(h, 10)) + list(range(h))
    k = cycle.index(c)
    return transpose(cycle[:k]) + transpose(cycle[k:])


def pickup(word):
    i, j, k = [i for i, x in enumerate(word[:10]) if x in (4, 5)]
    return transpose(list(range(i - 1, -1, -1)) + [LEG]) + transpose(list(range(j, k)))


@lru_cache(None)
def witnesses():
    n, _, f, active_n, *_ = contract(0)
    p, index, g, active_p, *_ = contract(1)
    blocks = []
    for h in range(10):
        block = np.zeros((3, 3), dtype=int)
        for words, active in ((n, active_n), (p, active_p)):
            for i in active:
                w = words[i][:h] + (0,) + words[i][h:]
                f0 = fields(w, 0)
                t = turn(w)
                assert len(t) == 18
                m, r = run(w, f0, t)
                assert m == w and r == fields(w, 1)
                assert run(m, r, reversed(t)) == (w, f0)
                if words is p:
                    continue
                route = pickup(w)
                m, r = run(w, f0, route)
                assert pickup(m) == route and r == fields(m, Q[m[-1]])
                # An open pickup preserves the closing seam. The positive
                # arm now has b=-3. Restore b=0 by three unit excursions.
                route = route + (turn(m) * (-Q[m[-1]]))
                m, r = run(w, f0, route)
                assert r == fields(m, 0)
                assert run(m, r, reversed(route)) == (w, f0)
                if m[-1] == 5:
                    idx = index[m[:h] + m[h + 1 :]]
                    block += np.outer(g[idx], f[i])
                else:
                    assert f[i, 0] and m[-1] == 4
        assert np.array_equal(block, app.S * np.diag([0, 1, 1]))
        blocks.append(block)
    return np.array(blocks), [10 * len(active_n), 10 * len(active_p)]


def average(p, a2):
    # Keep the winding variance on both arms, including the vacancy.
    total = sum(n * app.finite(p, a2, 2 * b) for n, b in zip(SLOTS, B[p]))
    shift = F(10 * a2, 2 * 4 * 18)
    assert (app.D * shift).denominator == 1
    balanced = app.finite(p, a2, -3 * p)
    op = balanced + int(app.D * shift) * np.eye(30, dtype=int)
    assert np.array_equal(total, 8 * op)
    return op, shift


def moving(p, a2):
    average(p, a2)
    h, even, odd = folded(p, a2)
    u, e, _ = even
    v, f, _ = odd
    gap = difference(f, e)
    assert gap[0] > 0
    theta = STEP * float(sum(gap) / 2)
    orders = [[j for j in range(10) if j != hole] for hole in range(10)]
    _, vecs = np.linalg.eigh(h[:3, :3] / app.D)
    receiver = vecs[::-1, 0]
    psi = (u + np.exp(-2j * theta) * v) / np.sqrt(2)
    arrival = float(abs(psi[-3:] @ receiver) ** 2)
    assert arrival > 0.91
    charges = profile(p, orders, u.reshape(10, 3) ** 2)
    if not p:
        left, centre, right = charges["groups"]
        assert centre > 0 and max(left, right) < 0
    return (
        u,
        e,
        dict(
            even_groups=charges["groups"],
            even_shells=charges["shells"],
            gap_x1e18=scaled(gap, 18),
            doublet_arrival_2T=arrival,
        ),
    )


def tagged_transfer(a2, g):
    # One actual launch. Select the compact P receiver on the far end.
    # The early pulse can excite all 30 modes. Keep a bound for all of them.
    def pair(p):
        h, (u, e, _), (v, f, _) = folded(p, a2)
        angle = STEP * float(sum(difference(f, e)))
        return h, np.stack([u, v]), np.array([1, np.exp(-1j * angle)])

    _, n, zn = pair(0)
    h, p, zp = pair(1)
    _, cols = np.linalg.eigh(h[-3:, -3:] / app.D)
    receiver = np.r_[np.zeros(27), cols[:, 0]]
    source = n.sum(axis=0) / np.sqrt(2)
    early = g @ source
    rp, xp = p @ receiver, p @ early
    main = abs(rp @ (zp * xp))
    tail = np.sqrt((1 - rp @ rp) * (early @ early - xp @ xp))
    late = abs(receiver @ g @ n.T @ zn) ** 2 / 2
    at_zero = float((receiver @ early) ** 2)
    assert 0 < tail < main and at_zero < 1e-5
    pad = 1e-7
    return dict(
        at_zero=at_zero,
        early_2T=[(main - tail - pad) ** 2, min(1, (main + tail + pad) ** 2)],
        early_tail_amplitude=tail,
        late_2T=late,
    )


def switched(p, a2, ring, leg, t, cycles):
    # Finite return switching with the ideal continuous rank monitor.
    out = np.eye(30, dtype=complex)
    for length, b in zip(SLOTS, B[p]):
        mat = ring * app.finite(p, a2, 2 * b) / app.D
        mat += np.eye(30) * ((leg - ring) * p * a2 / 4)
        e, u = np.linalg.eigh(mat)
        dt = length * t / (8 * cycles)
        out = ((u * np.exp(-1j * dt * e)) @ u.T) @ out
    return np.linalg.matrix_power(out, cycles)


def direct(n, p, g, a2, i, j, amp, q):
    # Early and late pickup before the P filter. For the reverse run
    # reverse the slot order (transpose, since each generator is real).
    errors = []
    readings = []
    for k in (16, 256):
        tol = 0
        rows = []
        for t in (1, 2):
            a = switched(0, a2, i, j, t, k)
            b = switched(1, a2, i, j, t, k)
            x, y = p @ b @ g @ n, p @ g @ a @ n
            xr, yr = n @ a.T @ g.T @ p, n @ g.T @ b.T @ p
            row, rev = banks(x, y), banks(xr, yr)
            assert np.allclose(
                row, (rev[0], rev[1], rev[3], rev[2]), atol=1e-12, rtol=0
            )
            ideal = banks(amp * np.exp(1j * t * q), amp)
            tol = max(tol, max(abs(z - w) for z, w in zip(row, ideal)))
            rows.append(row)
        errors.append(tol)
        readings.append(rows)
    if i:
        assert errors[1] < errors[0]

    # Read the phase without assuming equal magnitudes for finite cycles.
    def pointer(row):
        return np.angle(complex(row[0] - row[1], row[2] - row[3]))

    one, two = map(pointer, readings[-1])
    assert abs(two - 2 * one) < 5e-4
    return one, dict(counters_at_256=readings[-1], max_counter_error_16_256=errors)


def controls(a2):
    positive, _ = average(1, a2)
    single = app.finite(1, a2, -2)
    tilt = single[-3:, -3:] - single[:3, :3]
    assert np.array_equal(12 * tilt, app.D * a2 * np.eye(3, dtype=int))
    alternative = app.finite(1, a2, 0) + app.finite(1, a2, -6)
    extra = F(10 * a2, 18)
    assert np.array_equal(
        alternative - 2 * positive, int(2 * app.D * extra) * np.eye(30, dtype=int)
    )
    return dict(static_tilt=str(F(a2, 12)), wide_P_extra=str(extra))


def test_duty(a2, blocks):
    n, en, nobs = moving(0, a2)
    p, ep, pobs = moving(1, a2)
    amp = float(
        sum(
            x @ mat @ y for x, mat, y in zip(n.reshape(10, 3), blocks, p.reshape(10, 3))
        )
        / app.S
    )
    g = np.kron(np.eye(10), blocks[0] / app.S)
    assert amp > 0.8 and abs(p @ g @ n - amp) < 1e-12
    whole = difference(en, ep)
    leg = F(a2, 4)
    ring = [q + leg for q in whole]
    assert whole[1] < 0 < ring[0]
    # Compute phases from the two exposure counters and their inverse.
    rows = {}
    rates = []
    for i, j in ((1, 1), (2, 1), (1, 0), (0, 1)):
        q = i * float(sum(ring) / 2) - j * float(leg)
        measured, row = direct(n, p, g, a2, i, j, amp, q)
        rates.append(measured)
        rows[f"ring{i}_leg{j}"] = row
    both, twice, solo, reference = rates
    assert max(abs(twice - both - solo), abs(both - reference - solo)) < 1e-4
    assert abs(solo - float(ring[0])) < 1e-4
    # A uniform total-charge term adds zero to both complete arms.
    # A term switched with each local element is distinguishable.
    shift = -F(1, 4)
    assert ring[1] + shift < 0
    assert [r + shift - (leg + shift) for r in ring] == whole
    return dict(
        N=nobs,
        P=pobs,
        duty_twice=a2,
        common_added_price=str(average(1, a2)[1]),
        pickup_probability=amp**2,
        tagged=tagged_transfer(a2, g),
        whole_x1e12=scaled(whole, 12),
        ring_x1e12=scaled(ring, 12),
        leg_price=str(leg),
        ring_minus_quarter_x1e12=scaled([r + shift for r in ring], 12),
        controls=controls(a2),
        counts=rows,
    )


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, float):
        return round(float(x), 12)
    return x


def refresh():
    identity = app.check()
    blocks, count = witnesses()
    return clean(
        dict(
            enrollment={
                k: identity[k]
                for k in (
                    "release",
                    "manifest_sha256",
                    "enrollment_sha256",
                    "rim",
                    "leg",
                    "hand",
                )
            },
            plan_sha256=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            checked_words_by_sector=count,
            pickup_per_hole_x1296=blocks[0].tolist(),
            durations=SLOTS,
            integer_currents=B,
            hand_switch_probability=np.sin(0.5) ** 2,
            readings=[test_duty(a2, blocks) for a2 in (2, 1)],
        )
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    output = refresh()
    print(json.dumps(output, indent=2))

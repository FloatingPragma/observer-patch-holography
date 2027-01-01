"""Finite geometric response using the clock and angle preparations. Standard library."""
import cmath
import math
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE / "gowdy.py"))
TAU = 2 * math.pi
DELTA = 1 / 1024
BINS = 64


def phase(turns):
    return cmath.exp(1j * TAU * turns)


def unit(z):
    assert abs(z) > 1e-10
    return z / abs(z)


def distance(z, w):
    return abs(cmath.phase(z * w.conjugate())) / TAU


def close(got, want):
    assert abs(got - want) < 5e-11, (got, want)


def travel(x):
    return x + 3 / (10 * math.pi) * math.sin(TAU * x)


def data(k, original, copied, shift, extra):
    # t=p=1. Travelling harmonics balance the residual charge.
    out = {}
    for index, count in [(1, 2 * k), (2, k)]:
        h, g = CLOCK["hankel"](index)
        if index == 2:
            h, g = h.conjugate(), g.conjugate()
        amp = math.sqrt(count / 8)
        out[index] = (amp * h, -index * amp * g)
    # Other harmonics have a real velocity/coordinate ratio, hence zero charge.
    radii = {3: .12, 4: .14, 5: .1005, 6: .201}
    if extra:
        radii[7] = .071
    for j, radius in radii.items():
        angle = {3: original / 4, 5: copied / 6, 7: .16}.get(j, 0)
        z = radius * phase(angle)
        out[j] = (z, (j - 4.5) * z)
    return {j: (phase(j * shift) * z, phase(j * shift) * v)
            for j, (z, v) in out.items()}


def metric(modes):
    # At t=p=1, P=phi-log(t), P_tau=Pi-1.
    # Compute lambda_tau, lambda_tautau and lambda_theta first.
    samples = []
    for i in range(BINS):
        x = i / BINS
        u, w, ww, uw = -1., 0., 0., 0.
        for j, (z, v) in modes.items():
            osc = phase(j * x)
            u += 2 * (v * osc).real
            w += 2 * (1j * j * z * osc).real
            ww -= 2 * j * j * (z * osc).real
            uw += 2 * (1j * j * v * osc).real
        rate = u*u + w*w
        accel = 2*u*ww + 2*w*w + 2*w*uw
        samples.append((rate, accel, 2*u*w))
    # Quadratic fields have spatial degree <=14. No aliasing at this grid size.
    close(sum(row[2] for row in samples) / BINS, 0)
    response, curvature = {}, {}
    for j in (1, 11, 12):
        rate, accel, slope = (sum(row[col] * phase(-j*i/BINS)
                                  for i, row in enumerate(samples)) / BINS
                              for col in range(3))
        a_tau, a_tt, a_xx = rate / 4, (accel - rate) / 4, 1j*j*slope / 4
        curvature[j] = 2 * (a_tt - a_xx)
        response[j] = curvature[j] + 2 * a_tau
    return response, curvature


def reading(modes):
    combined = {1: 0j, 11: 0j}
    for a in [-1, 1]:
        for b in [-1, 1]:
            flipped = dict(modes)
            for j, sign in [(5, a), (6, b)]:
                flipped[j] = tuple(sign * u for u in modes[j])
            pattern, bare = metric(flipped)
            for j in combined:
                combined[j] += a * b * pattern[j] / 4
    z5, z6 = modes[5][0], modes[6][0]
    close(combined[1], 60 * z5.conjugate() * z6)
    close(combined[11], -60 * z5 * z6)
    for u in combined.values():
        assert 1.2 <= abs(u) <= 1.22412
    doubled = unit(-combined[11]) * unit(combined[1]).conjugate()**11
    oriented = unit(z5) * unit(combined[1]).conjugate()**5
    close(doubled, oriented**2)
    return doubled, oriented, pattern, bare


def check():
    total = 0
    for k in (1, 2):
        for label, orientation in (("A", 1), ("B", -1 if k == 1 else 1)):
            value, speed = CLOCK["clock"](k, label, 1)
            close(value, 0)
            assert orientation * speed > 0
        for original in [.017, .19, .43, .71, .901]:
            copied = original + DELTA/2
            assert abs(travel(copied) - travel(original)) <= DELTA
            for shift in [0, .139]:
                modes = data(k, original, copied, shift, False)
                doubled, oriented, pattern, bare = reading(modes)
                close(oriented, phase(copied))
                assert distance(doubled, phase(2*original)) <= 5*DELTA
                close(pattern[11], -60*modes[5][0]*modes[6][0])
                close(pattern[12], -36*modes[6][0]**2)
                assert 1.44 <= abs(pattern[12]) <= 1.468944
                close(unit(-pattern[11])**12 * unit(-pattern[12]).conjugate()**11,
                      doubled)
                assert abs(bare[11]-pattern[11]) > 1e-3
                more = data(k, original, copied, shift, True)
                second, other, contaminated, _ = reading(more)
                close(other, oriented)
                close(second, doubled)
                assert all(abs(contaminated[j]-pattern[j]) > .1 for j in (11, 12))
                reversed_pair = dict(modes)
                for j in (5, 6):
                    reversed_pair[j] = tuple(-u for u in modes[j])
                third, reversed_angle, _, _ = reading(reversed_pair)
                close(third, doubled)
                close(reversed_angle, -oriented)
                total += 1
    print(f"{total} phase and field checks, both clock sectors, two angular origins")
    print("Removing expansion fails. Mode 7 affects the raw coefficients only.")
    print("A half-turn of the copy survives only in the oriented readout.")
    print(f"Oriented first quarter {travel(.25):.9f}, "
          f"translated {travel(.75)-travel(.5):.9f}, doubled {0.5:.1f} for half.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()

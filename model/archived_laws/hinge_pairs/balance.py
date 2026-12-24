"""Infer a spatial relation without the zero component. Test a new panel from launch."""

from fractions import Fraction as Q
import json
import numpy as np
from .panels import collect


def solve(a, b, c):
    """Solve c = u*a+v*b. Require rank two and verify every entry."""
    a, b, c = [x.ravel() for x in (a, b, c)]
    i = next((k for k, x in enumerate(a) if x), None)
    if i is None:
        raise ValueError("No spatial response")
    for j in range(len(a)):
        den = a[i] * b[j] - b[i] * a[j]
        if den:
            u = Q(c[i] * b[j] - c[j] * b[i], den)
            v = Q(c[j] * a[i] - c[i] * a[j], den)
            if np.any(c != u * a + v * b):
                raise ValueError("No common relation")
            return u, v
    raise ValueError("Nonunique relation")


def cosine(initial, second, gain):
    idx = next((i for i, x in enumerate(initial.ravel()) if x), None)
    if idx is None:
        raise ValueError("Silent setting")
    c = Q(second.flat[idx], gain**2 * initial.flat[idx])
    if not -1 <= c <= 1 or np.any(
        c.numerator * gain**2 * initial != c.denominator * second
    ):
        raise ValueError("Different phase within the panel")
    return c


def fit(h, h2, next_h, gain):
    # No unfiltered field or zero component enters. Use only the odd half.
    c, k = solve(h, h2, next_h)
    return -k / (2 * gain**2), (1 - c / gain**2) / 2


def project(powers, mask, relations):
    v, h, h2, h3 = powers
    combined = h2.copy()
    for part, (a, b) in zip((~mask, mask), relations, strict=True):
        if np.any(h3[:, part] != a * h2[:, part] + b * h[:, part]):
            raise ValueError("Different spatial spectrum")
        combined[:, part] -= a * h[:, part] + b * v[:, part]
    if np.any(combined[:, mask]):
        raise ValueError("Unexpected zero component on the odd half")
    return combined


def verify(values, expected, gain):
    # No measured term after launch is fed back.
    a, b = 1, expected * gain**2
    for v in values[1:]:
        if np.any(v != b * values[0]):
            raise ValueError("Wrong predicted continuation")
        a, b = b, 2 * expected * gain**2 * b - gain**4 * a
    if cosine(values[0], values[1], gain) != expected:
        raise ValueError("Unexpected cosine")


def launch_forecast(initial, slope, offset, gain):
    """Represent the forecast by polynomial coefficients in H on the actual launch."""
    prior = np.zeros(11, dtype=object)
    now = prior.copy()
    now[0] = 1
    out = []
    for n in range(10):
        shift = np.roll(now, 1)
        shift[0] = 0
        nxt = gain**2 * ((1 - 2 * offset) * now - 2 * slope * shift)
        if n:
            nxt = 2 * nxt - gain**4 * prior
        prior, now = now, nxt
        out.append(np.tensordot(now, initial, axes=1))
    return np.stack(out)


def assess(three):
    (g, odd, train, _), (k, mask, blind, launch), (j, last, alias, _) = three
    result = []
    shared = None
    for i, w in enumerate(train):
        # Require that an absence covers the whole channel.
        if not w[0, 0].any():
            if w.any() or blind[i].any() or alias[i].any():
                raise ValueError("Missing contrast at training centre")
            result.append(None)
            continue
        if i and shared is None:
            raise ValueError("Missing simultaneous sum")
        _, h, h2, h3 = w
        relations = [solve(h2[0, p], h[0, p], h3[0, p]) for p in (~odd, odd)]
        failed = int(np.any(h3[0] != 9 * h2[0] - 18 * h[0], axis=1).sum())
        slope, offset = fit(h[0, odd], h2[0, odd], h[1, odd], g)
        project(w, odd, relations)
        forecast = launch_forecast(launch[i], slope, offset, k)
        if np.any(forecast != blind[i][0, 1:]):
            raise ValueError("Full panel forecast failed")
        held = project(blind[i], mask, relations)
        verify(held, 1 - 2 * offset, k)
        # Recheck on the third disk. Its zero component is also used below.
        zero = project(alias[i], last, relations)
        if i == 0:
            x, y = relations[0]
            if (x, y) != (9, -18):
                raise ValueError("Absent 3 and 6 settings")
            smaller = alias[i][2][:, ~last] - 6 * alias[i][1][:, ~last]
            shared = cosine(smaller[0], smaller[1], j)
            verify(smaller, shared, j)
        else:
            verify(zero, shared, j)
        result.append(
            dict(
                failed=failed,
                relations=[[str(a), str(b)] for a, b in relations],
                slope=str(slope),
                offset=str(offset),
                coincidence=str(shared),
                zero=str(cosine(held[0], held[1], k)),
                held=int(np.any(held[0] != 0, axis=1).sum()),
            )
        )
    return result


def survey(seed, control=False):
    digest, p = collect(seed, control)
    return dict(
        seed=seed,
        control=control,
        pilot=digest[0],
        sha256=digest[1],
        panels=[assess(p[:3]), assess(p[3:])],
    )


if __name__ == "__main__":
    import sys

    print(json.dumps(survey(int(sys.argv[1]), "--control" in sys.argv), indent=2))

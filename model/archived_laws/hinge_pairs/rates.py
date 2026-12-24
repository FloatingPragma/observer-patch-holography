"""Two local estimates from the measured returns. Fit no loading or phase target."""

import json
from collections import Counter
from fractions import Fraction
import numpy as np
from ..hinge.screen import Screen
from ..hinge import law
from ..hinge_corners.kernel import contacts
from ..hinge_corners.read import calibrate, recover
from .kernel import release


def split(z):
    total = z.sum(axis=-1, keepdims=True)
    return total, 3 * z - total


def turn(z):
    return np.roll(z, 1, axis=-1) - np.roll(z, -1, axis=-1)


def exterior(s, first):
    h, i, _ = [v[:, :, :3] for v in contacts(s, False)]
    signs = np.sign(first)

    def action(m):
        if m.shape[-1] == 1:
            return (signs[:, 0] * m[h[:, 0], 0]).sum(axis=-1, keepdims=True)
        return (signs * m[h, i]).sum(axis=-1)

    return action


def ratio(a, b):
    # Columns are homes. Refuse an inconsistent or nonintegral estimate.
    result = []
    for numer, denom in zip(a.T, b.T, strict=True):
        nz = np.flatnonzero(denom)
        if len(nz) == 0:
            result.append(None)
            continue
        i = nz[0]
        v, r = divmod(numer[i], denom[i])
        if r or np.any(numer != v * denom):
            raise ValueError("No constant raw coefficient")
        result.append(int(v))
    return result


def estimate(z, action, gain):
    if len(z) != 8:
        raise ValueError("Eight measured triples required")
    total, contrast = split(z)
    return scalar_rate(total, action, gain), contrast_rate(contrast, action, gain)


def scalar_rate(total, action, gain):
    if total.shape[-1] != 1:
        raise ValueError("Only sums allowed")
    sent = np.stack([action(x) for x in total[1:-1]])
    return ratio((total[2:] - gain**2 * total[:-2])[:, :, 0], sent[:, :, 0])


def contrast_rate(contrast, action, gain):
    if np.any(contrast.sum(axis=2)):
        raise ValueError("Only differences allowed")

    def change(a):
        return a[2:] - gain**2 * a[:-2]

    def det(a, b):
        return a[:, :, 0] * b[:, :, 1] - a[:, :, 1] * b[:, :, 0]

    external = np.stack([action(x) for x in contrast[1:-1]])
    internal = turn(contrast[1:-1])
    top, bot = det(change(contrast), external), det(internal, external)
    # When the external input vanishes either nonzero local component suffices.
    absent = np.all(external == 0, axis=2)
    for k in (0, 1):
        need = absent & (bot == 0)
        top[need], bot[need] = change(contrast)[:, :, k][need], internal[:, :, k][need]
    return ratio(top, bot)


def opening_counts(s, first, gain):
    peer, corner, back = [v[:, :, 0] for v in contacts(s, False)]
    initial = abs(first[peer, corner, back])
    marks = initial.sum(axis=1) - 6 * gain
    if np.any(marks % (2 * gain)):
        raise ValueError("No integral count")
    return marks // (2 * gain)


def observe(level, seed, control=False):
    s = Screen(level)
    root = 7 if level == 3 else 0
    rank = np.arange(s.n_corners)[::-1] if level == 3 else None
    if control:
        from ..hinge_corners.kernel import release as reference

        s, b, digest = reference(level, seed, 25, root, level == 3)
    else:
        b, digest = release(s, law.opening(s, seed), 25, root, rank)
    z = recover(s, b, False)
    gain = calibrate(s, b[:2], False)
    action = exterior(s, b[0])
    r = opening_counts(s, b[0], gain)
    return gain, digest, z, action, r


def advance(initial, rate, action, gain, count):
    """Use one measured coefficient per home. Initial data contain only the forecast sector."""
    if len(initial) != 2:
        raise ValueError("Two initial readings required")
    x = list(initial)
    for _ in range(count):
        x.append(gain**2 * x[-2] + rate * (action(x[-1]) + turn(x[-1])))
    return np.stack(x[2:])


def matches(predicted, observed):
    return int(np.all(predicted == observed, axis=2).sum())


def gradient(contrast, rate, action, gain):
    # Rolling predictions on the same held positions, at lag two.
    total = 0
    for i in range(6, len(contrast) - 2):
        v = contrast[i]
        plain = (
            2 * gain**2 * v
            - gain**4 * contrast[i - 2]
            + rate * action(rate * action(v))
            - 3 * rate**2 * v
        )
        extra = rate * (action(rate * turn(v)) - rate * action(turn(v)))
        if np.any(plain + extra != contrast[i + 2]):
            raise ValueError("Unexplained contrast term")
        total += int(np.any(plain != contrast[i + 2], axis=1).sum())
    return total


def forecast(z, action, gain):
    scalar, contrast = estimate(z[:8], action, gain)
    u, v = split(z)
    n = len(z) - 8
    out = dict(
        missing_sums=[i for i, x in enumerate(scalar) if x is None],
        missing_differences=[i for i, x in enumerate(contrast) if x is None],
    )
    if None not in scalar:
        a = np.array(scalar, dtype=object)[:, None]
        out.update(
            differences=matches(advance(v[6:8], a, action, gain, n), v[8:]),
            gradient_changes=gradient(v, a, action, gain),
        )
    if None not in contrast:
        b = np.array(contrast, dtype=object)[:, None]
        out["sums"] = matches(advance(u[6:8], b, action, gain, n), u[8:])
    return out, scalar, contrast


def survey(control=False):
    data = []
    for level, seed in ((0, 14130248), (2, 14130249), (3, 14130250)):
        gain, digest, z, action, r = observe(level, seed, control)
        report, scalar, contrast = forecast(z, action, gain)
        counts = Counter(zip(r.tolist(), scalar, contrast, strict=True))

        def scaled(x):
            return str(Fraction(x, gain)) if x is not None else None

        report.update(
            level=level,
            seed=seed,
            control=control,
            gain=gain,
            sha256=digest,
            by_load=[
                [k, scaled(a), scaled(b), n]
                for (k, a, b), n in sorted(counts.items(), key=lambda item: item[0][0])
            ],
        )
        data.append(report)
    return data


if __name__ == "__main__":
    import sys

    print(json.dumps(survey("--control" in sys.argv), indent=2))

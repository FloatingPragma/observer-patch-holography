"""Compare square balance and the shape of the three replies on complete spheres."""

from collections import Counter
import json
from flint import arb, ctx, fmpq as Q
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_ratio.agreement import switched
from . import balance, kernel, prepare, rays, relay


def enclose(raw, eps=relay.EPS):
    return np.array([arb(v, eps) for v in raw.flat], dtype=object).reshape(raw.shape)


def consistent(left, right):
    a, b = arb(left), arb(right)
    return a.is_finite() and b.is_finite() and a.overlaps(b)


def damaged(x, y, recipient):
    false = y.copy()
    false[:, recipient] += np.array([17, -4, 9])
    z = balance.correct(x, false)
    false[:, (recipient + 1) % 3] += np.array([17, -4, 9])
    if max(abs(balance.correct(x, false) - z)) < 1:
        raise ValueError("Two false recipients did not spoil the comparison")
    return z


def check(x, y, home, each):
    inputs, returns = enclose(x), enclose(y)
    inputs[0] = x[0]
    returns[0] = y[0]
    for j in range(2, len(x) - 1):
        prediction, basis, delta = balance.predict(inputs[: j + 1], returns[: j + 1])
        result = returns[j + 1]
        if not all(
            consistent(a, b) for a, b in zip(prediction.flat, result.flat, strict=True)
        ):
            raise ValueError("Withheld reply missed")
        if not all(a.rad() < Q(1, 10**9) for a in prediction.flat):
            raise ValueError("Broad prediction")
        # From here use only the post-delivery copies for the latest column.
        addresses = range(3) if each else [(home + j) % 3]
        decisions = []
        for i in addresses:
            measured = damaged(x[j], y[j + 1], i)
            gain = Q(5 + i, 4)
            direction = enclose(measured * gain, 2 * relay.EPS * gain)
            if np.any(abs(x[j] + y[j + 1] - measured[:, None]) > 4 * relay.EPS):
                raise ValueError("Inconsistent copy")
            miss = basis.excludes(direction)
            read = basis.change(direction)
            category = "singular"
            if read is not None:
                if not consistent(read, delta):
                    raise ValueError("Inconsistent measurements")
                tol = Q(1, 10**6)
                category = "wide"
                if read.rad() < tol:
                    category = (
                        "increase"
                        if read > tol
                        else "decrease" if read < -tol else "small"
                    )
            decisions.append((category, miss))
        if len(set(decisions)) != 1:
            raise ValueError("Changed verdict after fault")
        yield decisions[0]


def compare(x, y, eps, omit):
    # Correct each column at the reporting homes before normalizing.
    z = enclose(
        np.stack(
            [damaged(x[i], y[i + 1], i % 3) for i in range(int(omit), len(x) - 1)]
        ),
        2 * eps,
    )
    ratios = [v / sum(abs(v)) if sum(abs(v)) > 0 else v * 0 for v in z]
    incoming = enclose(x[:-1], eps)
    incoming[0] = x[0]
    q = y[0, :, 0].copy()
    history, calibrated, status = balance.infer(
        q, incoming.sum(axis=2), ratios, None if omit else sum(z[0])
    )
    # Only the scorer gets the independent history.
    outgoing = enclose(y[:-1], eps)
    outgoing[0] = y[0]
    balance_s = 1 + (
        (incoming * incoming - outgoing * outgoing).sum(axis=(1, 2))
    ).cumsum() / (5 * sum(q * q))
    for a, b in zip(history, balance_s[: len(history)], strict=True):
        if not consistent(a, b):
            raise ValueError("Reconstructed history disagrees")
    return calibrated, len(history), status


def histories(s, homes, records, bits, omit=False):
    lengths = Counter()
    calibrations = 0
    with ctx.workprec(176):
        for h in homes:
            x, y = balance.contacts(s, h, records)
            first, n, why = compare(x, y, Q(1, 2 ** (bits + 1)), omit)
            lengths[why, n] += 1
            calibrations += int(first)
    return dict(
        bits=bits,
        omit_first=omit,
        calibrations=calibrations,
        lengths=[[k, n, v] for (k, n), v in sorted(lengths.items())],
    )


def run(level):
    s = Screen(level)
    seed = 14130419 + level
    op = law.opening(s, seed)
    pilot = None
    homes = range(len(s.homes))
    cases = [(None, op)]
    if level == 3:
        homes = [63]
        first, pilot, _ = kernel.release(s, op, 1, bits=112)
        _, op = prepare.prepare_disk(s, first[0], 63, 10, 0, 1)
        cases = [(None, op)] + [(i, switched(s, op, [i])) for i in (7, 72)]
    rows = []
    for source, opening in cases:
        data, trace, error = kernel.release(s, opening, 10, bits=112)
        seen = rays.detector(data, error, relay.BITS)
        counts = Counter()
        excluded = 0
        with ctx.workprec(128):
            for h in homes:
                x, y = balance.contacts(s, h, seen)
                for category, miss in check(x, y, h, level == 3):
                    counts[category] += 1
                    excluded += int(miss)
        finer, refined, radius = kernel.release(s, opening, 10, bits=176)
        if not np.array_equal(seen, rays.detector(finer, radius, relay.BITS)):
            raise ValueError("Inconsistent coarse records")
        high = rays.detector(finer, radius, 96)
        stats = [
            histories(s, homes, seen, relay.BITS),
            histories(s, homes, high, 96),
            histories(s, homes, high, 96, True),
        ]
        rows.append(
            dict(
                source=source,
                sha256=trace,
                error=str(error),
                forecasts=sum(counts.values()),
                changes=dict(sorted(counts.items())),
                excluded=excluded,
                refined_sha256=refined,
                refined_error=str(radius),
                histories=stats,
            )
        )
    return dict(level=level, seed=seed, homes=len(homes), pilot=pilot, runs=rows)


if __name__ == "__main__":
    print(json.dumps([run(i) for i in range(4)], indent=2))

"""Retrospective comparisons on archive deliveries only. Entropies are in nats."""

import json
from math import sin, sqrt
import numpy as np
from scipy.stats import fisher_exact, hypergeom

from .. import cross, cross_read, runs, read as axes
from ...unison_relay.bell.certificate import S
from ...unison_reply import packet

A = np.array([[1], [-1]])
B = A.T
C = sin(5 / 18) / sqrt(2)
DOT = {-1: -1 / sqrt(5), 0: 1.0, 1: 1 / sqrt(5)}


def table(corr, mean_b=0.0):
    return (1 + mean_b * B + corr * A * B) / 4


def information(p):
    independent = np.outer(p.sum(1), p.sum(0))
    use = p > 0
    return float(p[use] @ np.log(p[use] / independent[use]))


def summary(t, model):
    n = int(t.sum())
    return dict(
        n=n,
        counts=t.tolist(),
        agreement=float(t.trace() / n),
        empirical_nats=information(t / n),
        predicted_nats=information(model),
    )


def conditional_difference(minus, plus):
    """Null: independent signs in both arms, conditioning on each pair of margins."""

    def law(t):
        return hypergeom(int(t.sum()), int(t[0].sum()), int(t[:, 0].sum()))

    first, second = law(minus), law(plus)
    x = np.arange(int(minus[0].sum()) + 1)
    threshold = int(minus[0, 0] - plus[0, 0])
    return float(first.pmf(x) @ second.cdf(x - threshold))


def paired(arm, reverse):
    i, t, h = arm
    j, r, g = reverse
    if i != j or t.keys() != r.keys() or any(not np.array_equal(t[s], r[s]) for s in t):
        raise ValueError("intervention changed field or appointments")
    different = h != g
    if different.sum() != int(different[1, 9]):
        raise ValueError("unexpected change outside second sign at 9")
    return int(different[1, 9])


def current():
    cal = cross_read.prepare()
    counts = {q: np.zeros((2, 2), int) for q in cross.POLARITIES}
    work = {q: [] for q in counts}
    companions = cross.load(reverse=True)
    changes = 0
    for q, k, u, arm in cross.load():
        if k >= cross.N:
            continue  # bisections of a detector threshold, never random trials
        if u is not None:
            raise ValueError("threshold draw")
        value, a, b = cross_read.compare(arm, q, cal)
        counts[q][int(a < 0), int(b < 0)] += 1
        work[q].append(value)
        if q:
            other_q, other_k, probe, reverse = next(companions)
            if (other_q, other_k, probe) != (q, k, None):
                raise ValueError("phase pairing")
            changes += paired(arm, reverse)
    if next(companions, None) is not None or any(
        t.sum() != cross.N for t in counts.values()
    ):
        raise ValueError("trial count")
    rows = {}
    for q, t in counts.items():
        rows[q] = dict(
            **summary(t, table(-q * C, -0.25)),
            work=float(np.mean(work[q])),
            independence_p=float(fisher_exact(t).pvalue),
        )
    return dict(
        by_gain=rows,
        work_half_difference=(rows[1]["work"] - rows[-1]["work"]) / 2,
        work_se=sqrt(3 / (2 * cross.N)) / 6,
        conditional_upper_tail=conditional_difference(counts[-1], counts[1]),
        payment_pairs=2 * cross.N,
        changed_at_9=changes,
    )


def detector():
    counts = {d: np.zeros((2, 2), int) for d in DOT}
    for name, g, _, arm in runs.load():
        if name == f"open-{runs.SEED}":
            ref = arm
            if tuple(cross_read.gains(ref)[:, 2]) != (0, 1):
                raise ValueError("second impulse")
            models = axes.tables(ref, False)["joint"]
            for i, j in np.ndindex(6, 6):
                np.testing.assert_allclose(
                    models[i, j], table(DOT[S[i, j]]), atol=1e-12, rtol=0
                )
        if g == 1:
            # identify checks the preparation, work meters and opening signs
            i, j, a, b = axes.identify(arm, ref, g)
            counts[int(S[i, j])][a, b] += 1
    rows = {str(DOT[d]): summary(t, table(DOT[d])) for d, t in counts.items()}
    return dict(
        by_dot=rows,
        fixed_meter=float((ref[1]["lo"][1, 2] + ref[1]["hi"][1, 2]) / 12 + 1 / 12),
        agreement_p=float(
            fisher_exact(
                [[t.trace(), t.sum() - t.trace()] for t in (counts[0], counts[-1])]
            ).pvalue
        ),
    )


def report():
    gap = 1 + 1 / sqrt(5)
    return dict(
        receipts={
            b.name: packet.digest(b) for b in (cross.BOOK, cross.PAIR_BOOK, runs.BOOK)
        },
        current=current(),
        detector=detector(),
        ideal=dict(
            connected_coefficient_for_work=-1 / (6 * C),
            predicted_detector_difference=-gap / (6 * C),
            minimum_max_error=gap / (6 * (gap + 2 * C)),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=2))

"""Independent terminal increments after the original two settings."""

from itertools import product
import json
from flint import arb, acb, arb_mat, ctx
from . import inverse, third_runs
from .. import ambiguity as am
from ...watch import ratio
from ....unison_reply import packet, front
from ....unison_loom import reader


def evaluate(paths, x):
    """Both components of each contrast, with common increments only on 1 and 2."""
    residual = []
    jac = []
    for s, path in enumerate(paths):
        z, J, _ = am.evaluate(path, [x[0], x[1], x[2 + s]])
        residual.extend([z.real, z.imag])
        for row in J.tolist()[:2]:
            jac.append(
                [*row[:2]] + [row[2] if s == i else arb(0) for i in range(len(paths))]
            )
    return residual, arb_mat(jac)


def rival(paths):
    # Deliberately keep the third analyser out of this comparison.
    c = [
        arb(v)
        for v in (
            "1.5009037431333596",
            "1.1607510685007376",
            "0.3029535036329584",
            "0.3979956070983743",
        )
    ]
    radius = arb("1e-8")
    target, _ = evaluate(paths[:2], [1] * 4)
    value, J = evaluate(paths[:2], c)
    _, box = evaluate(paths[:2], [x + arb(0, radius) for x in c])
    left = J.mid().inv().mid()
    err = left * arb_mat([[a - b] for a, b in zip(value, target, strict=True)])
    remainder = (
        arb_mat([[int(i == j) for i in range(4)] for j in range(4)]) - left * box
    )
    contraction = max(sum(abs(v).upper() for v in row) for row in remainder.tolist())
    correction = max(abs(v).upper() for v in err.entries())
    if not correction + radius * contraction < radius or left.det().contains(0):
        raise ValueError("no root")
    return dict(
        components=[ratio.bounds(x + arb(0, radius)) for x in c],
        contraction_upper=ratio.bounds(contraction)[1],
        correction_upper=ratio.bounds(correction)[1],
    )


def model(paths):
    coeff, freq = inverse.expansion(paths)

    def one(s):
        return [(a[s], v) for a, v in zip(coeff, freq, strict=True)]

    return [one(s) for s in range(len(paths))]


def projection(terms, goal, h, coordinates, pad):
    """A necessary constraint on the first two increments, after eliminating the third."""
    y = [
        a * acb(0, sum(u * v for u, v in zip(coordinates, row, strict=True))).exp()
        for a, row in terms
    ]
    err = goal - sum(y)
    J = [
        acb(0, 1) * sum(a * row[k] for a, (_, row) in zip(y, terms, strict=True))
        for k in range(3)
    ]
    re, im = err.real + pad, err.imag + pad
    if abs(re) > h * sum(abs(x.real) for x in J) or abs(im) > h * sum(
        abs(x.imag) for x in J
    ):
        return None

    def wedge(u):
        return u.real * J[2].imag - u.imag * J[2].real

    a, b = wedge(J[0]), wedge(J[1])
    rhs = re * J[2].imag - im * J[2].real
    if abs(rhs) > h * (abs(a) + abs(b)):
        return None
    return [a, b, rhs]


def shared(rows, half):
    A = arb_mat([[a, b] for a, b, _ in rows])
    B = arb_mat([[r] for _, _, r in rows])
    L = A.transpose()
    gram = L * A
    if not gram.det() > 0:
        return True
    x = gram.solve(L * B)
    if any(abs(v) > half for v in x.entries()):
        return False
    return (A * x).overlaps(B)


def cover(paths, targets, depth=15):
    """Project three independent third increments onto a common pair."""
    terms = model(paths)
    curvature = [
        sum(abs(a) * sum(abs(v) for v in row) ** 2 / 2 for a, row in term)
        for term in terms
    ]
    pending = {(0, 0): [{0} for _ in paths]}
    trace = []
    for k in range(depth + 1):
        h = arb(21) / (20 * 2**k)
        pads = [arb(0, h * h * c) for c in curvature]
        kept = {}
        trials = triples = 0
        for key, groups in pending.items():
            u, v = [h * (2 * i + 1) for i in key]
            constraints = []
            for s, indices in enumerate(groups):
                branch = {}
                for i in indices:
                    trials += 1
                    row = projection(
                        terms[s], targets[s], h, (u, v, h * (2 * i + 1)), pads[s]
                    )
                    if row is not None:
                        branch[i] = row
                if not branch:
                    break
                constraints.append(branch)
            if len(constraints) != len(paths):
                continue
            if k < 6:
                kept[key] = [set(g) for g in constraints]
                continue
            for tail in product(*constraints):
                triples += 1
                if not shared(
                    [g[i] for g, i in zip(constraints, tail, strict=True)], h
                ):
                    continue
                out = kept.setdefault(key, [set() for _ in paths])
                for group, i in zip(out, tail, strict=True):
                    group.add(i)
        trace.append([len(pending), trials, triples, len(kept)])
        if not kept:
            raise ValueError("no solution")
        if k < depth:
            pending = {
                (2 * a + i, 2 * b + j): [
                    {2 * v + d for v in g for d in (0, 1)} for g in groups
                ]
                for (a, b), groups in kept.items()
                for i, j in product((0, 1), repeat=2)
            }

    def hull(indices, n=1):
        return [
            ratio.bounds(2 * h * min(indices))[0],
            ratio.bounds(2 * h * (max(indices) + n))[1],
        ]

    common = [hull(group) for group in zip(*kept, strict=True)]
    terminal = [
        hull([v for g in kept.values() for v in g[s]]) for s in range(len(paths))
    ]
    total = [
        hull([a + b + v for (a, b), g in kept.items() for v in g[s]], 3)
        for s in range(len(paths))
    ]
    return dict(depth=depth, trace=trace, common=common, terminal=terminal, total=total)


def infer():
    paths = inverse.operations()
    previous = inverse.runs.brackets(False)
    train = third_runs.brackets(False)
    _, (i, t, h) = next(third_runs.load(False))
    paths.append(
        am.path(
            reader.layout(i),
            front._words(i)[:3],
            t["lab"][:3],
            t["lo"][:3],
            t["hi"][:3],
        )
    )
    brackets = [[previous[s, j] for j in range(3)] for s in (0, 1)]
    brackets.append([train[1, j] for j in range(3)])
    targets = [inverse.fringe(b)[0] for b in brackets]
    return paths, targets, brackets[-1]


def report():
    with ctx.workprec(160):
        paths, targets, training = infer()
        branch = rival(paths)
        cover_result = cover(paths, targets)
        nominal = am.evaluate(paths[2], [1, 1, 1])[2]
        expected = inverse.fringe(training)[1]
        held = third_runs.brackets(True)[1, 3]
        if not inverse.threshold(held).overlaps(expected) or any(
            not inverse.threshold(pair).overlaps(p)
            for pair, p in zip(training + [held], nominal, strict=True)
        ):
            raise ValueError("prediction")
        count = []
        for book, _ in (third_runs.TRAIN, third_runs.TEST):
            rows = json.loads(book.read_bytes())["cases"]
            count.append(
                dict(
                    book=packet.digest(book),
                    arms=len(rows),
                    seals=sum(len(v["seals"]) for v in rows.values()),
                    writes=sum(v["writes"] for v in rows.values()),
                )
            )
        return dict(
            two_setting_rival=branch,
            cover=cover_result,
            training=training,
            sinusoid=ratio.bounds(expected),
            fourth=held,
            receipts=count,
            nominal=[ratio.bounds(x) for x in nominal],
        )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))

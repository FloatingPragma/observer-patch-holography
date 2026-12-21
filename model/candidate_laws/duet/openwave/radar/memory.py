"""Read nine memory coordinates from payments starting and ending at home 1."""

from decimal import Decimal
import json
from pathlib import Path
import sys

from flint import acb_mat, arb, ctx

from . import bounds, generate

OUT = Path(__file__).with_suffix(".json")
HISTORIES = ("252", "522")
TEST = ("", "2", "22", "55")
VECTOR = (-37, -336, 2997, 2997)


def payment_maps(phase):
    """Sum all permitted waits before the next payment. Column action on mixtures."""
    graph = generate.opening(0)
    assert graph.mesh.n == 20 and graph.reserve2.tolist() == [7] + [6] * 19
    neighbours = {i: {} for i in range(20)}
    for edge, axis in zip(graph.mesh.pair, graph.mesh.port, strict=True):
        i, j = map(int, edge)
        neighbours[i][j] = neighbours[j][i] = int(axis)
    assert sorted(neighbours[1]) == [0, 2, 5] and sorted(neighbours[2]) == [1, 3, 9]
    assert 2 not in neighbours[5]
    eye, _, turns, projections = bounds.geometric()
    identity = bounds.channel(eye)
    a = (-arb(1) / 16).exp()
    tau = (projections[0] + projections[1] * a) * (1 / (1 + 2 * a))
    launch = acb_mat([[tau[i // 3, i % 3]] for i in range(9)])
    trace = acb_mat([[int(i % 4 == 0) for i in range(9)]])
    d = ((arb(5).sqrt() - 3) / 32).exp()
    z = (-arb(1) / 32).exp()
    maps = {}
    for h in (1, 2, 5):
        ready, meter = bounds.filters(projections, int(h == 2))
        if not phase:
            wait = meter - ready
            diag = sum(
                (
                    projections[g]
                    * ((arb(g) - 3 - int(h == 2) * arb("0.5")) / 32).exp()
                    for g in range(2)
                ),
                acb_mat(4, 4),
            )
            ready = bounds.channel(diag)
            meter = ready + wait
        loss = (identity - meter) * 165
        for k, axis in neighbours[2].items():
            for u in turns[axis]:
                loss += (
                    (identity - bounds.channel(u))
                    * ready
                    * (13 * d * (z if h == k else 1))
                )
        jumps = {
            j: ready * (2 * d * (1 if h == 2 else z))
            if 2 in (h, j)
            else identity * (2 * z * d * d)
            for j in neighbours[h]
        }
        # Every outgoing payment ends the stay. Keep the selected one.
        for jump in jumps.values():
            loss += jump
        occupation = loss.inv()
        for j, jump in jumps.items():
            maps[h, j] = jump * occupation
    loops = {str(i): maps[i, 1] * maps[1, i] for i in (2, 5)}
    return (
        launch,
        trace,
        loops,
        {j: trace * maps[1, j] for j in neighbours[1]},
        maps[1, 2],
    )


def after(word, start, operators):
    for c in word:
        start = operators[c] * start
    return start


def value(x):
    assert x.imag.contains(0)
    return x.real


def words(phase):
    start, trace, operators, stop, _ = payment_maps(phase)

    def prob(word, end=None):
        row = trace if end is None else stop[end]
        return value((row * after(word, start, operators))[0, 0])

    return prob


def gram(prob):
    p = {x[::-1] + y: prob(x[::-1] + y, 0) for x in TEST for y in TEST}
    score = sum(
        i * j * p[x[::-1] + y]
        for x, i in zip(TEST, VECTOR, strict=True)
        for y, j in zip(TEST, VECTOR, strict=True)
    )
    return p, score


def prediction(prob):
    """Learn both loop updates from words containing at most one 2."""
    q = [prob("5" * k) for k in range(19)]
    H = acb_mat([[q[i + j + 1] for j in range(9)] for i in range(9)])
    inverse = H.inv()
    maps = {}
    for c in "25":
        D = acb_mat(
            [[prob("5" * (j + 1) + c + "5" * i) for j in range(9)] for i in range(9)]
        )
        maps[c] = D * inverse
    predicted = {}
    for word in HISTORIES:

        def mass(sequence):
            return value(after(sequence, acb_mat([[p] for p in q[:9]]), maps)[0, 0])

        predicted[word] = 3 * mass(word + "2") / mass(word)
    return q, value(H.det()), predicted


def decimal(x, places):
    """Certify an absolute error of less than half a unit in the last place."""
    scale = 10**places
    k = int((x * scale + arb("0.5")).floor().unique_fmpz())
    result = str(Decimal(f"{k}e-{places}"))
    assert abs(x - arb(result)) * scale < arb("0.5")
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with ctx.workprec(448):
        read = words(True)
        # Supply only these rounded observations, including uncertainty, to the fit.
        inputs = {"5" * j for j in range(19)}
        inputs.update("5" * (j + 1) + "2" + "5" * i for i in range(9) for j in range(9))
        data = {word: decimal(read(word), 84) for word in sorted(inputs)}
        assert len(data) == 100

        def reported(word):
            return arb(data[word], "1e-84")

        q, det, predicted = prediction(reported)
        assert arb("-7.002e-170") < det < arb("-7.001e-170")
        assert q[17] > arb("1.16e-16")
        held = {}
        for word, estimate in predicted.items():
            chance = read(word)
            direct = read(word, 2) / chance
            assert word not in inputs and word + "2" not in inputs
            assert chance > arb("0.0012")
            assert abs(estimate - direct) < arb("1e-14")
            held[word] = dict(
                prefix=decimal(chance, 22),
                observed=decimal(direct, 22),
                predicted=decimal(estimate, 14),
            )
        gap = predicted["522"] - predicted["252"]
        assert arb("2.125e-5") < gap < arb("2.126e-5")
        closed, score = gram(read)
        _, zero = gram(words(False))
        limit = sum(map(abs, VECTOR)) ** 2 * arb("1.8e-13")
        assert score < -limit and zero > limit
        return dict(
            inputs=data,
            shifted_det_bounds=["-7.002e-170", "-7.001e-170"],
            held=held,
            closed={k: decimal(v, 24) for k, v in sorted(closed.items())},
            weights=list(VECTOR),
            quadratic=decimal(score, 24),
            zero_phase=decimal(zero, 24),
        )


def verify():
    data = collect()
    if json.loads(OUT.read_text()) != data:
        raise ValueError("Changed memory test")
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["held"])

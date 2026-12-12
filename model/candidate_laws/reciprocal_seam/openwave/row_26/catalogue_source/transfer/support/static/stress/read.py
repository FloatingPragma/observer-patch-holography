"""Recover the action price of every partial static transfer after one count."""

from argparse import ArgumentParser
from cmath import exp, phase
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import asin, sqrt
from pathlib import Path

from sympy import Matrix, eye, zeros

from .. import read as star

HERE = Path(__file__).resolve().parent
GAMMA = F(1, 108)
V_MIN = F(179, 180)


def circulation(start, links, C, indices):
    """Drive all non-bridge contacts with one word preserving each stock."""
    faces = sorted({k for j in indices for k, v in enumerate(C[j, :61]) if v})
    local = C[list(indices), faces]
    for signs in sorted(
        product((-1, 0, 1), repeat=len(faces)), key=lambda s: sum(map(abs, s))
    ):
        u = local * Matrix(signs)
        if all(u[i] or not any(C[j, :]) for i, j in enumerate(indices)):
            break
    else:
        raise AssertionError("no drive")
    word = ()
    for f, sgn in zip(faces, signs, strict=True):
        if sgn:
            circuit, w = star.source.turn(start, links, C[:, f], indices)
            word += circuit if w == sgn * C[:, f] else circuit[::-1]
    jump, done, tags = star.source.stroke(start, links, word)
    assert done == start and all(i == j for i, j in tags.items())
    assert jump == C[:, faces] * Matrix(signs)
    return word, jump


def edges(m):
    return [(j, b) for j in range(m) for b in range(1 << m) if not b & (1 << j)]


def measure(m, drive, cost, visibility, offset=None):
    """All conditional X+iY estimates. Offset is common between zero and one."""
    base, excited = {}, {}
    for j, b in edges(m):
        gap = cost[b | (1 << j)] - cost[b]
        phase0 = 0 if offset is None else offset[j, b]
        zero = exp(1j * phase0)
        for output, mult in [(base, 0), (excited, 1)]:
            frequency = GAMMA * (1 + 2 * mult * drive[j]) + gap / 3
            raw = exp(1j * (phase0 - float(frequency))) * visibility[j]
            output[j, b] = raw / zero
    return base, excited


def invert(m, drive, base, excited):
    """Reconstruct relative action prices from one-edge differences."""
    electric = {}
    for i, t in enumerate(drive):
        if t:
            electric[i] = -phase(excited[i, 0] / base[i, 0]) / (2 * t)
            for j, b in edges(m):
                if i == j:
                    assert (
                        abs(-phase(excited[i, b] / base[i, b]) / (2 * t) - electric[i])
                        < 1e-12
                    )
    delta = {(j, b): -3 * phase(base[j, b]) for j, b in edges(m)}
    recovered = {0: 0.0}
    for j, b in sorted(delta, key=lambda p: p[1].bit_count()):
        target = b | (1 << j)
        value = recovered[b] + delta[j, b]
        if target in recovered:
            assert abs(recovered[target] - value) < 1e-12
        recovered[target] = value
    return electric, recovered


def banks(theta):
    # Conditional positive X and Y probabilities on the c5 transverse blank.
    z = exp(-1j * float(theta))
    return [
        [
            round(min(p, p * float(V_MIN)) / 2 + 0.5, 10),
            round(max(p, p * float(V_MIN)) / 2 + 0.5, 10),
        ]
        for p in (z.real, z.imag)
    ]


def check(geometry, row):
    links, owners, D, C, _ = geometry
    pair = row["centres"]
    moves = row["swaps"]
    m = len(moves)
    start = {
        i: 5 if i in pair else 1 if i in row["donors"] else 4 if i in star.UPPERS else 0
        for i in owners
    }
    indices = tuple(links.index(tuple(sorted(e))) for e in moves)
    columns = [star.source.stroke(start, links, (k,))[0] for k in indices]
    P = Matrix.hstack(*columns)
    low = D.T * Matrix([-int(i in pair) for i in owners])
    assert P.T * P == eye(m) and P.T * low == zeros(m, 1)
    assert (D * P).T * (D * P) == 2 * eye(m)
    word, u = circulation(start, links, C, indices)
    assert not any(D * u)
    t = list(map(int, P.T * u))
    assert max(map(abs, t)) <= 2
    states = []
    for mask in range(1 << m):
        run = tuple(k for j, k in enumerate(indices) if mask & (1 << j))
        inc, stocks, _ = star.source.stroke(start, links, run)
        q = tuple(star.source.Q[stocks[i]] for i in owners)
        assert D * (low + inc) == Matrix(q)
        assert inc.dot(inc) == mask.bit_count()
        states.append(q)
    assert len(set(states)) == 1 << m
    charges = [F(0)] * (1 << m)
    base, shift = measure(m, t, charges, [float(V_MIN)] * m)
    electric, total = invert(m, t, base, shift)
    assert all(abs(z - float(GAMMA)) < 1e-12 for z in electric.values())
    assert abs(total[(1 << m) - 1] - float(F(row["work"]))) < 1e-12
    assert all(abs(total[b] - b.bit_count() / 36) < 1e-12 for b in total)
    result = dict(
        centres=pair,
        contacts=moves,
        orders=len(states),
        comparisons=len(base),
        current_word=word,
        directed_preload=t,
        calibrated=sorted(electric),
        unresolved=[i for i in range(m) if i not in electric],
        conditional_banks=[banks(GAMMA * (1 + 2 * v)) for v in t],
        price_by_number_of_swaps=[str(F(k, 36)) for k in range(m + 1)],
        full_price=row["work"],
    )
    if tuple(pair) == star.MAIN:
        a, b = map(owners.index, (919, 918))
        assert (918, 919) in links
        charges = [F((q[a] - q[b]) ** 2, 72) for q in states]
        assert charges[0] == charges[-1] == 0
        base, shift = measure(m, t, charges, [float(V_MIN)] * m)
        coeff, total = invert(m, t, base, shift)
        assert len(coeff) == m
        assert all(
            abs(total[b] - b.bit_count() / 36 - float(charges[b])) < 1e-12
            for b in total
        )
        result["hidden_interaction"] = dict(
            donors=[919, 918],
            amplitude="1/72",
            changed_orders=sum(z != 0 for z in charges),
            affected_comparisons=sum(
                charges[b] != charges[b | (1 << j)] for j, b in edges(m)
            ),
            conditional_at_919=[banks(GAMMA + F(sign, 216)) for sign in [1, -1]],
        )
    return result


def run(collider=None):
    data = json.loads(star.OUT.read_bytes())
    for key, file in [
        ("geometry", star.leak.halo.PARENT),
        ("halo", star.leak.halo.HALO),
    ]:
        assert sha256(file.read_bytes()).hexdigest() == data[key]
    geometry = star.chart(collider)
    readings = [check(geometry, row) for row in data["choices"]]
    assert sqrt(12) / 648 < 1 - float(V_MIN)
    alpha = asin(2 * sqrt(2) * 1e-5 / float(V_MIN))
    assert alpha < 3e-5 and 4 * alpha < 1 / 216
    prefix = ("manifest_sha256", "lead", "release", "run", "blocks")
    return dict(
        **{k: data[k] for k in prefix},
        visibility_lower=str(V_MIN),
        baseline=banks(GAMMA),
        orders=sum(x["orders"] for x in readings),
        comparisons=sum(x["comparisons"] for x in readings),
        calibrated=sum(len(x["calibrated"]) for x in readings),
        cuts=readings,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    p.add_argument("--collider", type=Path)
    args = p.parse_args()
    out = json.dumps(run(args.collider), indent=2)
    if args.verify:
        assert json.loads(out) == json.loads((HERE / "readings.json").read_bytes())
        print("Verified five phase calibrations and all 512 conditional comparisons.")
    else:
        print(out)

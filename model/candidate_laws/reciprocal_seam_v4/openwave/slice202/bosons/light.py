"""Light tests on the inherited ten-face field with booked source alternatives."""

import json
from math import cos, cosh, exp, expm1

import numpy as np

from .inputs import load
from .....reciprocal_seam.electric import swap_term
from .....reciprocal_seam.openwave.row_04.quantum_flight.launch import Field


SCOPE = (
    "Isolated ten faces with fixed exterior. The face across the source seam is omitted. "
    "Sharp receiver values through count two agree with the declared chart. "
    "Later responses, permanent zeros and quantum calibration do not transfer by that check."
)


def shape(trial):
    loops = [
        list(zip(face, face[1:] + face[:1], strict=True)) for face in trial["faces"]
    ]
    edges = sorted({tuple(sorted(edge)) for path in loops for edge in path})
    assert len(edges) == trial["distinct_edges"]
    c = np.zeros((len(edges), 10))
    for i, path in enumerate(loops):
        for u, v in path:
            c[edges.index(tuple(sorted((u, v)))), i] = 1 if u < v else -1
    return Field(c, np.ones(10), edges, 0)


def pulse(room, u, v, q):
    j = np.zeros(len(room.edges))
    j[room.edges.index(tuple(sorted((u, v))))] = q if u < v else -q
    return j


def prepare(trial, room):
    a, b = trial["source"]["offsets"]
    q = trial["source"]["primary"][0]
    assert q and sorted((trial["stock"][str(a)][1], trial["stock"][str(b)][1])) == [
        -3,
        0,
    ]
    (rim,) = [f for f in trial["faces"] if a in f and b in f]
    sign = 1 if rim[(rim.index(a) + 1) % 6] != b else -1
    path = [rim[(rim.index(a) + sign * i) % 6] for i in range(6)]
    assert path[-1] == b

    # Positive names may be unresolved. Give every stock a separate identity.
    def route(steps):
        stock = {int(i): i for i in trial["stock"]}
        labels = {(0, 0): 0, (1, 1): 1, (1, 0): 4, (1, -3): 5}
        labels = {i: labels[tuple(x)] for i, x in trial["stock"].items()}
        shots = []
        for u, v in steps:
            write = swap_term(labels[stock[u]], labels[stock[v]])
            shots.append(pulse(room, u, v, write.flux))
            stock[u], stock[v] = stock[v], stock[u]
        return stock, shots

    moves = list(zip(path[:-1], path[1:], strict=True))
    left, direct = route([(a, b)])
    right, via = route(moves + moves[-2::-1])
    original = pulse(room, a, b, q)
    assert left == right and len(via) == 9 and not (original + direct[0]).any()
    loop = original + sum(via)
    assert np.array_equal(abs(loop), abs(q * room.c[:, trial["faces"].index(rim)]))
    # After the direct exchange the mean deviations from the reference vanish. Wait eight more counts.
    d = room.write @ original
    for j in via:
        d = room.phase * (d + room.write @ j)
    return original, path, via, d


def read(trial):
    room = shape(trial)
    u, v = trial["receiver"]["offsets"]
    detector = pulse(room, u, v, 1) @ room.field
    sigma = float(np.linalg.norm(detector))
    src = trial["source"]
    entry = dict(
        kind=trial["kind"], source=src["offsets"], receiver=[u, v], vacuum_rms=sigma
    )
    if not src["primary"][0]:
        return dict(**entry, sharp_N=0, sharp_one=0, sharp_steps=[0] * 12)
    original, path, via, d = prepare(trial, room)
    sharp = room.write @ original
    n0 = float(np.vdot(sharp, sharp).real)
    # Static contribution to that link cancels when differencing with stop zero.
    steps = [
        float(2 * detector @ ((room.phase**t - 1) * sharp).real) for t in range(1, 13)
    ]
    n = float(np.vdot(d, d).real)
    r = exp(-n / 2)
    loss = -expm1(-n / 2)
    records = []
    unit = detector / sigma
    for t in range(13):
        w = unit @ (room.phase**t * d)
        x, y = map(float, (w.real, w.imag))

        # Normalized Y=(E-midpoint)/sigma. Unwind unit-variance vacuum noise
        # in the characteristic function, u=1/2 and 1.
        def score(k):
            plain = cos(k * x)
            cross = cosh(k * y)
            return np.array(
                [(plain - r * cross) / loss, (plain + r * cross) / (1 + r), plain]
            )

        half = score(0.5)
        full = score(1.0)
        check = (1 + full) / 2 - half**2
        predicted = -r * ((cos(0.5 * x) - cosh(0.5 * y)) / loss) ** 2
        assert abs(check[0] - predicted) < 1e-12
        # Extra apparatus. Phase cycle on this normalized oscillator only.
        m = float(abs(w) ** 2)
        mean = m / (2 * loss)
        pairs = m * mean
        records.append(
            dict(
                free_count=t,
                midpoint=x * sigma,
                imaginary=y,
                half_cosine=(half * exp(-0.125)).tolist(),
                cosine=(full * exp(-0.5)).tolist(),
                witness=check.tolist(),
                local_one=mean * exp(-m),
                second=1 + 2 * mean,
                fourth=3 + 12 * mean + 6 * pairs,
                local_one_interval=[mean - pairs, mean],
            )
        )
    return dict(
        **entry,
        sharp_N=n0,
        sharp_one=n0 * exp(-n0),
        sharp_steps=steps,
        bypass=path,
        writes=[int(j.sum()) for j in via],
        bypass_N=n,
        overlap=r,
        herald=loss / 2,
        one_given_herald=n * exp(-n) / (2 * loss),
        one_and_herald=n * exp(-n) / 4,
        neither=loss / 2,
        both=loss / 2,
        single_click_each=r / 2,
        one_floor=1 - 3 * loss / 2,
        records=records,
    )


def report():
    d = load()
    return dict(
        manifest_sha256=d["manifest_sha256"],
        scope=SCOPE,
        arms=["dark", "bright", "dephased"],
        readings=[read(trial) for trial in d["light"]],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))

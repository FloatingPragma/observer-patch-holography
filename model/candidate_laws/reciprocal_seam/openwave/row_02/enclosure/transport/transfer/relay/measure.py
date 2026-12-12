"""One local comparison of two stationary charge placements on the native open chart."""

import argparse
from collections import defaultdict
import cmath
from fractions import Fraction as F
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import sympy as sp

from ..quiet import measure as q
from . import pilot

OUT = Path(__file__).with_name("readings.json")
# Indices 0..8 refer to the nine changed links in increasing address order.
# A star marks a splitter or a routed exchange using the local charge flag.
WORD = "0 8 5 2* 4 1 2* 5 8 0 2* 1 4 3 2* 2 5 7 6* 5 2 3 6* 7"
ROUTE = (664, 645, 666, 688, 996, 700, 691)


def gates():
    answer = []
    for step in WORD.split():
        k = int(step[0])
        if not step.endswith("*"):
            answer.append(("X", k))
        elif len(answer) == 3:
            answer.append(("S", k))
        else:
            # Chronological order. Z tests negative charge at the left end.
            answer.extend([("Z", k), ("D", k), ("Z", k), ("S", k)])
    return answer


def evolve(state, ops, links, code, owners):
    """Keep every output, signed link increments and initial owner tags."""
    for op, k in ops:
        i, j = map(owners.index, links[k])
        out = defaultdict(complex)
        for (tags, readings), v in state.items():
            a, b = code[tags[i]], code[tags[j]]
            if op == "Z":
                out[tags, readings] += v * (-1 if q.Q[a] == -3 else 1)
                continue
            swap = q.cut.source.r.lead.m.t.swap_term(a, b)
            assert (swap.left, swap.right) == (b, a)
            new = list(tags)
            new[i], new[j] = new[j], new[i]
            write = list(readings)
            write[k] += swap.flux
            factor = 1
            if op != "X":
                assert op in ("S", "D")
                out[tags, readings] += v / sqrt(2)
                factor = (-1j if op == "S" else 1j) / sqrt(2)
            out[tuple(new), tuple(write)] += factor * v
        state = {k: v for k, v in out.items() if v != 0}
        assert abs(sum(abs(v) ** 2 for v in state.values()) - 1) < 1e-12
    return state


def read(state, code, links, owners, angle, mark=False):
    """Apply inverse, then read the original owner alone."""
    bank = defaultdict(dict)
    for key, v in state.items():
        arrived = code[key[0][owners.index(691)]] == 5
        bank[mark and arrived][key] = v * cmath.exp(1j * angle * arrived)
    inverse = [(dict(S="D", D="S").get(op, op), k) for op, k in gates()[::-1]]
    # A retained mark makes the two inputs incoherent. Combine probabilities.
    result = []
    for quad in (1, -1j):
        yes = 0
        for arm in bank.values():
            norm = sqrt(sum(abs(v) ** 2 for v in arm.values()))
            init = {
                key: v / norm * (quad if code[key[0][owners.index(691)]] == 5 else 1)
                for key, v in arm.items()
            }
            out = evolve(init, inverse, links, code, owners)
            for (tags, _), value in out.items():
                label = code[tags[owners.index(664)]]
                yes += abs(value * norm) ** 2 * (q.Q[label] == -3)
        result.append(round(yes, 12))
    return result


def test_arm(code, geometry, links, tagged):
    full, ids, d, c, _ = geometry
    owners = tuple(sorted(set(sum(links, ()))))
    start = (owners, (0,) * len(links))
    result = evolve({start: 1}, gates(), links, code, owners)
    assert len(result) == 2 and start in result
    (branch,) = set(result) - {start}
    tags, delta = branch
    assert abs(result[start] - 1 / sqrt(2)) < 1e-12
    assert abs(result[branch] + 1 / sqrt(2)) < 1e-12
    assert dict(zip(owners, tags, strict=True)) == {x: tagged[x] for x in owners}
    assert all(
        tags[owners.index(i)] == j
        for i, j in zip(ROUTE, ROUTE[1:] + ROUTE[:1], strict=True)
    )
    p = sp.Matrix([q.POTENTIAL.get(i, 0) for i in ids])
    jump = d.T * p
    assert jump.dot(jump) == 12 and not any(c.T * jump)
    assert [jump[full.index(e)] for e in links] == list(delta)
    assert all(code[i] in (0, 1, 4, 5) for i in owners)
    charges = sp.Matrix([q.Q[code[i]] for i in ids])
    work = F(int(jump.dot(jump) + 2 * p.dot(charges)), 36)
    duration = F(27, 3)
    angle = -duration * work
    star = d[ids.index(664), :].T
    assert all(jump[i] == v for i, v in enumerate(star) if v)
    local_work = F(int(star.dot(star)) + 2 * q.Q[code[664]], 36)
    assert not any(c.T * star) and local_work == F(-1, 12)
    # Change the three electric factors by one half at fixed duration.
    adjusted = angle + duration * local_work / 2
    # Distinct planted pilot: halve the matter exposure of the idle lower too.
    trial = F(1, 12)
    retimed = adjusted - duration * trial / 2
    receiver = angle - duration * trial
    return dict(
        initial=[code[i] for i in ROUTE],
        final=[code[tagged[i]] for i in ROUTE],
        work=str(work),
        after_27=read(result, code, links, owners, float(angle)),
        marked=read(result, code, links, owners, float(angle), True),
        half_gain=read(result, code, links, owners, float(adjusted)),
        half_plus_clock=read(result, code, links, owners, float(retimed)),
        selective=read(result, code, links, owners, float(receiver)),
    )


def run(collider=None):
    raw = q.OUT.read_bytes()
    data = json.loads(raw)
    geom = q.cut.chart(collider)
    full, ids, *_ = geom
    if collider:
        assert q.acquire(collider, ids) == data["owners"]
    base = q.sharp(data["owners"])
    links = [(a, b) for a, b, _ in data["tests"]["00"]["writes"]]
    # Send a vacancy to 645 without changing any electric reading.
    approach = q.cut.source.path(667, 645, full, range(len(full)))
    park = approach + approach[-2::-1]
    panels = {}
    for name in ("00", "10", "01", "11"):
        ready, _ = q.prepare(base, full, *map(int, name))
        shift, vacant, _ = q.cut.source.stroke(ready, full, park)
        assert not any(shift) and vacant[645] == 0 and ready[645] == 4
        cases = {}
        for label, code in (("upper", ready), ("vacancy", vacant)):
            _, arrived, tagged = q.stroke(code, full, q.MOVES)
            assert arrived[664] == code[645]
            for values in (arrived, code):
                assert all({values[a], values[b]} != {0, 6} for a, b in full)
            case = test_arm(code, geom, links, tagged)
            assert case["work"] == data["tests"][name]["work"]
            assert case["marked"] == [0.5, 0.5]
            cases[label] = case
        assert cases["upper"]["after_27"] == cases["vacancy"]["after_27"]
        panels[name] = cases
    for label in ("upper", "vacancy"):
        z = [
            complex(2 * x - 1, 2 * y - 1)
            for x, y in [p[label]["after_27"] for p in panels.values()]
        ]
        assert abs(z[1] * z[2] / z[0] - z[3]) < 1e-11
    return dict(
        **{
            k: data[k]
            for k in ("release", "run", "manifest_sha256", "footprint", "prefix")
        },
        source_sha256=sha256(raw).hexdigest(),
        links=[list(e) for e in links],
        sequence=WORD,
        route=list(ROUTE),
        park=[list(full[k]) for k in park],
        waits=27,
        panels=panels,
        calibration=pilot.calibrate(geom, q.prepare(base, full, 0, 0)[0]),
        rest_price=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    result = run(args.collider)
    if args.write:
        assert args.collider
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(OUT.read_bytes())
    print("Verified eight coherent terminal comparisons on both receiver references.")

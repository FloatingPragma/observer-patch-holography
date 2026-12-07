"""Count robust public words from two independent material writers on observer 0's chart."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
import json
from pathlib import Path

import sympy as sp

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from ...row_27.marked_front import measure as marked

HERE = Path(__file__).resolve().parent
RAW = marked.clock.m.SAMPLE
OUT = HERE / "readings.json"
CENTRE, BEACON = marked.O, marked.A
TAPS = [(CENTRE, 1597151119), (BEACON, 1597151107)]
HOMES = [1597150784, 1597151114]
READ_STARTS = (0, 5, 19)
ZERO, IDENTITY = sp.zeros(3), sp.eye(3)
WORDS = list(product((-1, 0, 1), repeat=2))


def edges(face):
    return list(zip(face, face[1:] + face[:1]))


def edge(u, v):
    return tuple(sorted((u, v)))


def survey(sample):
    graph, seams, faces = marked.charts(sample)
    central = next(f for f in faces if CENTRE in f and BEACON in f)
    left = next(f for f in faces if BEACON in f and f != central)
    right = next(f for f in faces if CENTRE in f and f != central)
    assert set(left).isdisjoint(right)
    rings = [left, central, right]
    rim = sorted({edge(*p) for f in rings for p in edges(f)})
    # Follow each incident directed face. BEACON missing enrolled slot is certified
    # only when the owner was surveyed; running off the sampled area is an error.
    rejected = 0
    for u, v in rim:
        for start, peer in ((u, v), (v, u)):
            slot = next(k for k, x in graph[start].items() if x == peer)
            current, port = start, slot
            traced = []
            for _ in range(7):
                assert current in graph
                if port not in graph[current]:
                    rejected += 1
                    break
                following = graph[current][port]
                assert following in graph
                back = next(k for k, x in graph[following].items() if x == current)
                traced.append(current)
                current, port = following, (back + 1) % 3
                if (current, port) == (start, slot):
                    assert any(set(f) == set(traced) for f in rings)
                    break
            else:
                raise AssertionError("Could not certify neighboring face")
    incidence = sp.Matrix(
        [
            [int((u, v) in edges(f)) - int((v, u) in edges(f)) for f in rings]
            for u, v in rim
        ]
    )
    k = incidence.T * incidence
    assert k == sp.Matrix([[6, -1, 0], [-1, 6, -1], [0, -1, 6]])
    return graph, seams, rings, rim, incidence, k, rejected


def calibration(graph, seams, rings, rim, incidence, k, homes=HOMES):
    # Assemble two independent -3 stock stations with six positive spectators.
    # Balance native Gauss readings by transport paths, and calibrate away all
    # three initial circulations; this does not change a single divergence.
    sites = {v for f in rings for v in f}
    paths = {}
    for home in homes:
        todo = deque([(home,)])
        visited = {home}
        group = []
        while todo and len(group) < 3:
            p = todo.popleft()
            if p[-1] not in sites and p[-1] not in paths:
                paths[p[-1]] = p
                group.append(p[-1])
            for y in sorted(graph[p[-1]].values()):
                if y in graph and y not in visited:
                    todo.append(p + (y,))
                    visited.add(y)
        assert len(group) == 3
    stocks = dict.fromkeys(graph, 4)
    for h in homes:
        stocks[h] = 5
    current = Counter()
    for spectator, p in paths.items():
        stocks[spectator] = 1
        return_path = list(reversed(p))
        for u, v in zip(return_path, return_path[1:]):
            current[edge(u, v)] += 1 if u < v else -1
    cycle_part = (
        incidence * k.inv() * incidence.T * sp.Matrix([current[e] for e in rim])
    )
    for e, c in zip(rim, cycle_part, strict=True):
        current[e] -= Q(c)
    parked = ElectricField(seams, current, faces=rings)
    divergence = parked.divergence()
    assert all(divergence.get(u, 0) == CHARGE_THIRDS[s] for u, s in stocks.items())
    assert all(sum(parked.read(*p) for p in edges(f)) == 0 for f in rings)
    return stocks, current


def write(graph, seams, rings, reference, stocks, word, reverse_order=False):
    matter = stocks.copy()
    field = ElectricField(seams, reference, faces=rings)
    indices = (1, 0) if reverse_order else (0, 1)
    for j in indices:
        turns = word[j]
        ring = rings[2 * j]
        home = HOMES[j]
        assert home in ring
        loop = ring[ring.index(home) :] + ring[: ring.index(home)]
        if turns < 0:
            loop = (home, *reversed(loop[1:]))
        for _ in range(abs(turns)):
            for u, v in edges(loop):
                assert v in graph[u].values()
                term = swap_term(matter[u], matter[v], field.read(u, v))
                matter[u], matter[v] = term.left, term.right
                field.apply_term(u, v, term)
    assert matter == stocks
    return field


def decoder(k, rim, c, tap):
    m = 2 * IDENTITY - k / 9
    t = ZERO.row_join(IDENTITY).col_join((-IDENTITY).row_join(m))
    line = c.row(rim.index(edge(*tap))) * (1 if tap[0] < tap[1] else -1) / 3
    row = line.row_join(sp.zeros(1, 3))
    w = sp.Matrix.vstack(*(row * t**n for n in range(6)))
    inverse = w.inv()
    odd = sp.Matrix([1, 0, -1])
    odd = odd * odd.T / 2
    invariants = []
    for projection, unit in ((IDENTITY - odd, 19), (odd, 18)):
        cross = -projection * m / 2
        q = projection.row_join(cross).col_join(cross.row_join(projection))
        assert t.T * q * t == q
        invariants.append(inverse.T * q * inverse / unit)
    return w, invariants


def local_trace(field, length=max(READ_STARTS) + 6):
    records = [[] for _ in TAPS]
    for _ in range(length):
        first = [field.read(*s) for s in TAPS]
        field.step()
        for i, tap in enumerate(TAPS):
            records[i].append(field.read(*tap) - first[i])
            assert field.read(*tap) == -field.read(*tap[::-1])
    return records


def class_values(m, n):
    return [(m + n) ** 2, (m - n) ** 2]


def outside_control(sample, graph, seams, rings, rim):
    _, _, available = marked.charts(sample)
    sources = [f for f in available if f not in rings]
    outside = sources[0]
    monitored = [(u, v) for u in (CENTRE, BEACON) for v in graph[u].values()]
    assert len(monitored) == 6 and all(edge(*p) in rim for p in monitored)
    assert all(
        not set(map(lambda p: edge(*p), edges(f))).intersection(rim) for f in sources
    )
    # Use the same fully balanced preparation for both arms; a third marker is
    # parked at the outward station in both. The other two writers stay put.
    shell = sorted({edge(*p) for f in available for p in edges(f)})
    c = sp.Matrix(
        [
            [int((u, v) in edges(f)) - int((v, u) in edges(f)) for f in available]
            for u, v in shell
        ]
    )
    home = outside[0]
    stocks, base = calibration(
        graph, seams, available, shell, c, c.T * c, homes=[*HOMES, home]
    )
    blank = ElectricField(seams, base, faces=available)
    pulse = ElectricField(seams, base, faces=available)
    parts = stocks.copy()
    for u, v in edges(outside):
        term = swap_term(parts[u], parts[v], pulse.read(u, v))
        parts[u], parts[v] = term.left, term.right
        pulse.apply_term(u, v, term)
    assert parts == stocks
    work = sum(pulse.read(*e) ** 2 - blank.read(*e) ** 2 for e in seams) / 2
    assert work == 27
    local = []
    for _ in range(7):
        assert all(blank.read(*e) == pulse.read(*e) for e in monitored)
        local.append(str(pulse.read(*outside[:2]) - blank.read(*outside[:2])))
        pulse.step()
        blank.step()
    assert local[0] == "3" and Q(local[1]) != Q(local[0])
    return dict(
        source=home,
        ring=outside,
        work=str(work),
        all_monitored_ports=monitored,
        disconnected_surveyed_faces=len(sources),
        appointments=7,
        own_readings=local,
        all_six_matched_at_every_comparison=True,
    )


def packing_budget(level, work_per_cell, error):
    # The bin side is one allowed read error. Round up the launch box
    # radius and then its grid length, keeping the comparison integer.
    cells = 20 * 4**level
    work = cells * work_per_cell
    ceil_root = isqrt(work) + (isqrt(work) ** 2 < work)
    bins = 1 + sp.ceiling(8 * ceil_root / (3 * error))
    bits = int(bins**3).bit_length()
    assert bins**3 < 2**bits
    return dict(
        cells=str(cells),
        work_per_cell=work_per_cell,
        unit_error=str(error),
        bins_per_launch_direction=str(bins),
        public_information_strict_upper_bits=bits,
    )


def run(sample):
    graph, seams, rings, rim, c, k, blocked = survey(sample)
    stocks, reference = calibration(graph, seams, rings, rim, c, k)
    decoders = [decoder(k, rim, c, tap) for tap in TAPS]
    gains = [[sum(abs(a) for a in q) for q in qs] for _, qs in decoders]
    # Q_total <= 76 and Q_total >= (2/9)||z||² on every allowed orbit.
    # Each local sample is one face component / 3, so its magnitude is < 7.
    eps = sp.Rational(1, 10)
    while max(v for g in gains for v in g) * (14 * eps + eps**2) >= sp.Rational(1, 2):
        eps /= 10
    words = []
    first_blocks = [set(), set()]
    for a, b in WORDS + [(2, 0), (0, -2)]:
        field = write(graph, seams, rings, reference, stocks, (a, b))
        swapped = write(
            graph, seams, rings, reference, stocks, (a, b), reverse_order=True
        )
        assert all(field.read(*s) == swapped.read(*s) for s in seams)
        excess = sum(field.read(*s) ** 2 - Q(reference.get(s, 0)) ** 2 for s in rim) / 2
        assert excess == 27 * (a * a + b * b)
        if excess > 54:
            continue
        traces = local_trace(field)
        values = class_values(a, b)
        for i, ((w, qs), trace) in enumerate(zip(decoders, traces, strict=True)):
            for n in READ_STARTS:
                y = sp.Matrix(trace[n : n + 6])
                assert all(
                    (y.T * q * y)[0] == v for q, v in zip(qs, values, strict=True)
                )
            first_blocks[i].add(tuple(trace[:6]))
        words.append(
            dict(
                winds=[a, b],
                work=str(excess),
                energies=values,
                first_six=[[str(v) for v in r[:6]] for r in traces],
            )
        )
    assert all(len(x) == 9 for x in first_blocks)
    early_gap = min(
        max(abs(a - b) for a, b in zip(p, q, strict=True))
        for all_blocks in first_blocks
        for p, q in combinations(all_blocks, 2)
    )
    assert early_gap > 2 * eps
    assert len({tuple(w["energies"]) for w in words}) == 4
    # Two opposite antisymmetric writes approach one another without permitting
    # the readers to align the launch. Measure both taps, without a fitted gain.
    plus = local_trace(write(graph, seams, rings, reference, stocks, (1, -1)), 6)
    minus = local_trace(write(graph, seams, rings, reference, stocks, (-1, 1)), 62)

    def difference(start):
        return max(
            abs(x - y)
            for p, m in zip(plus, minus, strict=True)
            for x, y in zip(p, m[start : start + 6], strict=True)
        )

    aligned, shifted = difference(0), difference(56)
    assert aligned > 4 and shifted < Q(1, 14)
    remote = outside_control(sample, graph, seams, rings, rim)
    # Traces of the three rotations. In F=Q(sqrt(2)) the two conjugate
    # quadratic discriminants have nonsquare rational norm; see proof.
    assert (178**2 - 2 * 24**2) == 4 * 17 * 449 and 12**2 - 2 == 142
    return dict(
        release=sample["release"],
        manifests_sha256=sample["manifests_sha256"],
        material_sha256=sha256(RAW.read_bytes()).hexdigest(),
        reader_seams=TAPS,
        independent_winding_homes=HOMES,
        faces=rings,
        unique_face_seams=len(rim),
        rejected_opposite_traces=blocked,
        gram=k.tolist(),
        work_budget=54,
        first_excluded_repeat_work=108,
        words=words,
        known_first_checkpoint_words=9,
        known_first_minimum_gap=str(early_gap),
        unsignalled_checkpoint_classes=4,
        registered_blocks=len(words) * len(READ_STARTS) * 2,
        read_appointments=list(READ_STARTS),
        local_decoder_determinants=[str(w.det()) for w, _ in decoders],
        invariant_absolute_coefficient_sums=[[str(v) for v in g] for g in gains],
        certified_error_per_signed_increment=str(eps),
        opposite_writes=dict(
            aligned_max_difference=float(aligned),
            unannounced_delay=56,
            delayed_max_difference=float(shifted),
        ),
        outside_control=remote,
        area_scaling_control=packing_budget(202, 54, eps),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    sample = json.loads(RAW.read_text())
    if args.archive:
        assert json.loads(json.dumps(marked.clock.m.aperture(args.archive))) == sample
    result = json.dumps(run(sample), indent=2, default=int) + "\n"
    if args.write:
        OUT.write_text(result)
    else:
        assert OUT.read_text() == result
    print(
        "Verified two independent writers, two six-read decoders and four robust unknown-checkpoint classes."
    )

"""Compare opposite routes around a three-station radar loop on the emitting clock."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

from ..localized_paths import measure as p

HERE = Path(__file__).resolve().parent
SAMPLE = HERE / "triangle-material.json"
D = (1597173356, 1597173359)
S, F = p.HEADS[0], p.HEADS[2]
GUARD = (1597173357, 1597173359)
HEADS = (D, S, F)
WINDOW = 15


def face_cones(row):
    @cache
    def trace(a, b):
        initial = (a, b)
        cycle = []
        for _ in range(6):
            cycle.append(a)
            ports = [v for v, _ in row(b)]
            a, b = b, ports[(ports.index(a) + 1) % 3]
            if (a, b) == initial:
                k = cycle.index(min(cycle))
                return tuple(cycle[k:] + cycle[:k])
        raise ValueError("Invalid native face")

    faces = set()
    for origin in HEADS:
        frontier = {p.edge(*origin)}
        seen = frontier.copy()
        for _ in range(WINDOW):
            rings = {trace(a, b) for edge in frontier for a, b in (edge, edge[::-1])}
            enabled = set()
            for ring in rings:
                for a, b in p.sides(ring):
                    k = dict(row(a))[b]
                    assert k == dict(row(b))[a]
                    if not k:
                        break
                else:
                    enabled.add(ring)
            faces.update(enabled)
            frontier = {
                p.edge(a, b) for ring in enabled for a, b in p.sides(ring)
            } - seen
            seen.update(frontier)
    return sorted(faces)


def acquire():
    cut = p.old.shell.native.st
    sources = []
    for name, h in cut.MANIFESTS.items():
        assert (
            sha256((cut.DEFAULT / name / "manifest.json").read_bytes()).hexdigest() == h
        )
        raw = p.old.pc.mounted_rows(cut.DEFAULT, int(name.split("-r")[1]))
        at = p.old.pc.services(raw)
        local = {}

        def row(u):
            if u not in local:
                local[u] = [[v, int(at(u).get(v, 0))] for v in raw(u)[0]]
            return local[u]

        face_cones(row)
        sources.append([[u, local[u]] for u in sorted(local)])
    assert sources[0] == sources[1]
    return dict(
        release="20261203-electric-seams-v1",
        manifests_sha256=cut.MANIFESTS,
        rows=sources[0],
    )


def radar(backgrounds, phase_hand, archive=False):
    sample = json.loads(SAMPLE.read_bytes())
    if archive:
        assert acquire() == sample
    faces = face_cones(dict(sample["rows"]).__getitem__)
    edges = sorted({p.edge(*e) for f in faces for e in p.sides(f)})

    @cache
    def history(strokes):
        field = p.ElectricField(edges, dict(strokes), faces=faces)
        rows = []
        for _ in range(WINDOW + 1):
            rows.append(tuple(field.read(*h) for h in HEADS))
            field.step()
        return rows

    def shot(head, amount):
        u, v = head
        return history(((p.edge(u, v), amount if u < v else -amount),))

    stocks = ((6, 4), (1, 4), (4, 1))
    current = [p.swap_term(*labels).flux for labels in stocks]
    assert current == [3, -1, 1]
    pulls = [shot(h, q) for h, q in zip(HEADS, current, strict=True)]
    scattering = shot(GUARD, -3)
    (launch_ring,) = [f for f in faces if tuple(reversed(D)) in p.sides(f)]
    # A second physically prepared source winding probes the one live face
    # of the D seam. Its signed transfer reconstructs the emitted single
    # edge waveform causally at the two remote relays, even while the
    # charge tag and converter are active on the same preparation.
    ring_fields = tuple(
        sorted((p.edge(a, b), 1 if a < b else -1) for a, b in p.sides(launch_ring))
    )
    winding = history(ring_fields)
    recovered = [pulls[0][0]]
    prev = recovered[0]
    for t in range(WINDOW):
        new = tuple(
            2 * now - old + Q(w, 3)
            for now, old, w in zip(recovered[-1], prev, winding[t], strict=True)
        )
        prev = recovered[-1]
        recovered.append(new)
    assert all(a == b for a, b in zip(recovered, pulls[0], strict=True))
    (clock_face,) = [f for f in faces if tuple(reversed(D)) in p.sides(f)]
    _, phase = phase_hand(clock_face, D, Q(1, 3), WINDOW)

    # Literal registered sharp stock swaps at S and F, with the same stock
    # charges across all commissioning branches, give the corresponding
    # impulses in this common linear field. Trigger each comparator only on
    # a new local increment relative to copies withholding the prior launch.
    def send(z, order, waits, pilot_gate=False):
        events = [(0, 0)]
        fields = [(0, pulls[0])]
        if z:
            fields.append((0, scattering))
        comparisons = []
        for previous, station in zip((0, *order), (*order, 0), strict=True):
            started = events[-1][1]
            leg = fields[-2:] if previous == 0 and z else fields[-1:]
            if previous == 0 and pilot_gate:
                leg = [(0, recovered)]
            seen = []
            for t in range(started, WINDOW + 1):
                q = sum(field[t - launch][station] for launch, field in leg)
                seen.append(q)
                if abs(q) >= Q(1, 2000000):
                    break
            else:
                raise ValueError("No return on a registered arm")
            assert all(v == 0 for v in seen[:-1])
            comparisons.append((station, t, q))
            if station:
                turn = t + waits.get(station, 0)
                events.append((station, turn))
                fields.append((turn, pulls[station]))
        return comparisons, fields

    responses = {}
    for z in (0, -3):
        for order in ((1, 2), (2, 1)):
            for hold in (0, 1):
                marks, fields = send(z, order, {1: hold})
                responses[z, order, hold] = marks
    ordinary = [responses[0, r, 0][-1][1] for r in ((1, 2), (2, 1))]
    converted = [responses[-3, r, 0][-1][1] for r in ((1, 2), (2, 1))]
    pilot = [send(-3, r, {}, True)[0][-1][1] for r in ((1, 2), (2, 1))]
    assert ordinary == pilot == [13, 13] and converted == [8, 12]
    for (z, order, hold), marks in responses.items():
        assert marks[-1][1] == responses[z, order, 0][-1][1] + hold
    # Absolute D histories keep the paid blank and both previous relays.
    # Remove only the final relay on the matched sham. All eight native
    # backgrounds are tested, without reading a remote microscopic label.
    minimum_tap = min(abs(x) for marks in responses.values() for _, _, x in marks)
    absolute = defaultdict(set)
    prior = defaultdict(set)
    for raw in backgrounds:
        baseline = history(tuple((e, v) for e, v in raw if e in edges))
        for z in (0, -3):
            for r in ((1, 2), (2, 1)):
                marks, fields = send(z, r, {})
                initial = 1 + int(bool(z))
                for k, (station, hit, _) in enumerate(marks):

                    def local(parts, n):
                        return tuple(
                            baseline[t][station]
                            + sum(f[t - a][station] for a, f in parts if a <= t)
                            for t in range(n)
                        )

                    old = [] if k == 0 else fields[: initial + k - 1]
                    now = fields[: initial + k]
                    x, y = local(now, hit + 1), local(old, WINDOW + 1)
                    assert x[:-1] == y[:hit] and x[-1] != y[hit]
                    absolute[z, r, k].add(x)
                    prior[r, k].add(y)

    def distance(x, y):
        return max(abs(a - b) for a, b in zip(x, y[: len(x)], strict=True))

    margins = {
        (z, r, k): min(distance(x, y) for x in words for y in prior[r, k])
        for (z, r, k), words in absolute.items()
    }
    assert min(margins.values()) > 0
    rows = []
    for (z, order, hold), marks in sorted(responses.items()):
        t = marks[-1][1]
        rows.append(
            dict(
                extra_current=z,
                direction="D-S-F-D" if order[0] == 1 else "D-F-S-D",
                hold_at_S=hold,
                private_hits=[[["D", "S", "F"][j], t, str(v)] for j, t, v in marks],
                home_elapsed_phase_radians=phase[t],
                local_sham_margins=[str(margins[z, order, k]) for k in range(3)]
                if not hold
                else None,
            )
        )
    return dict(
        material_sha256=sha256(SAMPLE.read_bytes()).hexdigest(),
        rows_reconstructed=len(sample["rows"]),
        faces=len(faces),
        backward_locality_steps=WINDOW,
        private_detector_threshold="1/2000000",
        smallest_resolved_mark=str(minimum_tap),
        source_clock_six_face=clock_face,
        independent_reconstructed_signal_loops_on_converted_source=pilot,
        ordinary_opposite_loops=ordinary,
        converted_opposite_loops=converted,
        converted_loop_phase_difference_radians=phase[12] - phase[8],
        vacancy_unconditioned_mean_loops=[
            str(Q(a + b, 2)) for a, b in zip(ordinary, converted, strict=True)
        ],
        reference_unconditioned_mean_loops=ordinary,
        rows=rows,
    )

"""Outer electric histories determine the seventeen inner curls and two later central visits."""

import argparse
import itertools
import json
from collections import defaultdict
from fractions import Fraction as F

import sympy as sy

from ...openwave.row_26 import face_balance as fb
from ...openwave.row_26 import rail_flux
from . import rail_glue
from .rail_motion import LABELS, prefix
from .registration import HERE, digest

# Fix a cyclic starting dart for each face, independently of chart enumeration.
# The order groups the six inner faces and the eleven adjacent faces.
SEED = [
    (7432, 7435),
    (7764, 7767),
    (7412, 7456),
    (7409, 7420),
    (7737, 7739),
    (7736, 7784),
    (7765, 7773),
    (7765, 7767),
    (7432, 7456),
    (7413, 7415),
    (7733, 7735),
    (7408, 7411),
    (7781, 7783),
    (7732, 7735),
    (7412, 7415),
    (7425, 7427),
    (4400, 4403),
]
# Two selections of nine distinct outward links. Common outer value records.
PANELS = {"left": ((1, 2), 0), "right": ((3, 6), -1)}
SCALE = 10**6
ZERO = sy.zeros(17, 1)


def matrix_norm(a):
    return max(sum(abs(x) for x in row) for row in a.tolist())


def curl(g, face, row):
    return sum(row[d] for d in g.boundary[face])


def report(field, edges):
    out = {}
    for e in edges:
        if field[e] != -field[e[::-1]]:
            raise ValueError("opposite ends disagree")
        out[e] = field[e]
        out[e[::-1]] = -field[e]
    return out


class Cut:
    """Assemble a cut using only the pinned cyclic registration."""

    def __init__(self, mount=False):
        source, homes, _, near, _ = rail_glue.inputs(mount)
        self.meta = source
        self.meta["shot"] = 0
        cfg = json.loads(rail_flux.OUT.read_bytes())
        assert cfg["chart_sha256"] == source["inputs"]["strand_chart.json"]
        rows = {i: r for i, *r in cfg["adjacency"]}
        assert all(near[i] == row for i, row in rows.items())
        source["inputs"]["rail_flux.json"] = digest(rail_flux.OUT)
        g = self.graph = rail_flux.Chart(rows)
        h = self.homes = [homes[k] for k in LABELS]
        self.tree = json.loads((HERE / "rail_signals.json").read_bytes())["edges"]
        self.edges = [(h[i], h[j]) for i, j, *_ in self.tree]
        active = [g.face(1597170000 + a, 1597170000 + b) for a, b in SEED]
        assert active == list(range(17))
        self.inner, self.ring = active[:6], active[6:]
        assert {g.face(*d) for e in self.edges for d in [e, e[::-1]]} == set(self.inner)

        def layer(region):
            return sorted(
                {g.face(y, x) for i in region for x, y in g.boundary[i]} - set(region)
            )

        assert layer(self.inner) == self.ring
        self.outer = layer(active)
        beyond = layer(active + self.outer)
        assert len(self.outer) == 18 and len(beyond) == 41
        self.read_edges = sorted(
            {tuple(sorted(e)) for j in self.outer for e in g.boundary[j]}
        )
        assert all(set(h).isdisjoint(e) for e in self.read_edges)
        self.cross = [
            [e for e in g.boundary[i] if g.index[e[::-1]] in self.outer]
            for i in self.ring
        ]
        self.mass = sy.diag(*(9 * g.area[i] for i in active))

        def counts(x, y):
            return sy.Matrix(
                [
                    [sum(g.index[e[::-1]] == j for e in g.boundary[i]) for j in y]
                    for i in x
                ]
            )

        self.lap = sy.diag(*(len(g.boundary[i]) for i in active)) - counts(
            active, active
        )
        self.drive = counts(active, self.outer)
        assert self.lap.is_symmetric() and self.lap[:6, 6:].rank() == 6
        assert (
            self.drive[6:, :].rank() == 10 and counts(self.outer, beyond).rank() == 18
        )
        self.step = 2 * self.mass - self.lap
        self.inc = sy.Matrix(
            [
                [
                    int(e in g.boundary[i]) - int(e[::-1] in g.boundary[i])
                    for e in self.edges
                ]
                for i in active
            ]
        )
        self.paths = sy.Matrix(prefix(self.tree))
        self.views = {key: Panel(self, *setup) for key, setup in PANELS.items()}
        assert set(self.views["left"].edges).isdisjoint(self.views["right"].edges)

    def opening(self, charges, turns=ZERO):
        """Add closed integer turns on the stopped field, after material evolution."""
        g = self.graph
        e = defaultdict(F)
        charges, turns = sy.Matrix(charges), sy.Matrix(turns)
        if (
            charges.shape != (11, 1)
            or turns.shape != (17, 1)
            or any(x.is_Integer is not True for x in (*charges, *turns))
        ):
            raise ValueError("Need eleven integer charges and seventeen integer turns")
        for d, w in zip(self.edges, self.paths.T * charges, strict=True):
            fb.add(e, d, F(int(w)))
        for i, k in enumerate(turns):
            for d in g.boundary[i]:
                fb.add(e, d, F(int(k)))
        # Net boundary charge is supplied at G. Only changes at fixed total are used.
        for j, x in enumerate(self.homes):
            assert sum(e[x, y] for y in g.rows[x] if y > 0) == int(
                charges[j] - (sum(charges) if j == 0 else 0)
            )
        return e

    def follow(self, e):
        g = self.graph
        z = [F(0)] * len(g.area)
        out = [(e, z)]
        for _ in range(4):
            out.append(fb.step(g, out[-1]))
        return out

    def surface(self, trace, scale=None):
        """Only paired exterior E. All boundary vertices lie outside the guide."""
        records = []
        for j, (e, _) in enumerate(trace[:3]):
            required = (
                self.read_edges
                if j < 2
                else [d for v in self.views.values() for d in v.edges]
            )
            r = report(e, required)
            if scale:
                r = {k: F(round(v * scale), scale) for k, v in r.items()}
            records.append(r)
        values = []
        prev = sy.zeros(len(self.outer), 1)
        for r in records[:2]:
            prev = prev - sy.Matrix(
                [curl(self.graph, i, r) / (9 * self.graph.area[i]) for i in self.outer]
            )
            values.append(prev)
        packets = {}
        for label, v in self.views.items():
            increments = [
                sy.Matrix([hi[d] - lo[d] for d in v.edges])
                for lo, hi in itertools.pairwise(records)
            ]
            packets[label] = sy.Matrix.vstack(*values, *increments)
        return packets

    def forecast(self, m, values, all_through_three=False):
        """Use two exterior visits only. Predict the six central profiles through visit four."""
        inv = self.mass.inv()
        old = sy.zeros(17, 1)
        now = -inv * m
        height = 17 if all_through_three else 6
        result = [now[:height, :]]
        for j in range(2 if all_through_three else 3):
            # At the last step the unknown drive vanishes on the first six rows.
            drive = (
                self.drive * values[18 * j : 18 * (j + 1), :]
                if j < 2
                else sy.zeros(17, 1)
            )
            old, now = now, inv * (self.step * now + drive) - old
            result.append(now[:height, :])
        return sy.Matrix.hstack(*result)

    def check(self, trace):
        g = self.graph
        actual = sy.Matrix([curl(g, i, trace[0][0]) for i in range(17)])
        held = sy.Matrix([[trace[j][1][i] for j in range(1, 5)] for i in self.inner])
        packets = self.surface(trace)
        rounded = self.surface(trace, SCALE)
        for name, view in self.views.items():
            data = packets[name]
            m = view.invert(data)
            assert m == actual
            assert view.invert(rounded[name], round_curls=True) == actual
            prediction = self.forecast(m, data[:36, :])
            assert prediction == held
            for j in (3, 4):
                dy = sy.Matrix(
                    [trace[j][0][e] - trace[j - 1][0][e] for e in self.edges]
                )
                assert self.inc[:6, :].T * prediction[:, j - 1] == dy
        return packets, actual, held


class Panel:
    def __init__(self, cut, drop, side):
        sel = [i for i in range(11) if i not in drop]
        self.edges = [cut.cross[i][side] for i in sel]
        self.f = [cut.ring[i] for i in sel]
        g = cut.graph
        outer_indices = [cut.outer.index(g.index[e[::-1]]) for e in self.edges]
        n = sy.eye(18)[outer_indices, :]
        mass = cut.mass[self.f, self.f]
        o = sy.eye(17)[self.f, :].col_join(cut.step[self.f, :])
        first = n.row_join(sy.zeros(9, 18)).row_join(sy.eye(9)).row_join(sy.zeros(9, 9))
        second = (
            (-cut.drive[self.f, :])
            .row_join(mass * n)
            .row_join(sy.zeros(9, 9))
            .row_join(mass)
        )
        h = first.col_join(second)
        self.independent = list(o.T.rref()[1])
        assert len(self.independent) == 17
        r = o[self.independent, :].inv(method="DM") * h[self.independent, :]
        self.reader = -cut.mass * r
        self.control = o * r - h
        self.check_norm = matrix_norm(self.control)
        self.norm = matrix_norm(self.reader)
        assert self.norm <= 2169

    def invert(self, raw, round_curls=False):
        if raw.shape != (54, 1):
            raise ValueError("Need two outer records and two oriented records")
        if matrix_norm(self.control * raw) > (
            self.check_norm / SCALE if round_curls else 0
        ):
            raise ValueError("inconsistent held crossing")
        y = self.reader * raw
        if round_curls:
            if 4 * self.norm >= SCALE:
                raise ValueError("insufficient resolution")
            near = y.applyfunc(lambda v: sy.Integer(round(F(int(v.p), int(v.q)))))
            if matrix_norm(y - near) > self.norm / SCALE:
                raise ValueError(
                    "Inconsistent with integer curls at registered resolution"
                )
            return near
        return y


def replay_independent(cut, inputs):
    """Use the Collider pulse implementation on a separately traced, larger field window."""
    import sys

    from .dial_field import rings

    directory = HERE.parents[5] / "large-defect-collider/science/paired_space"
    sys.path.insert(0, str(directory))
    try:
        from strand_signs import pulse
    finally:
        sys.path.pop(0)
    rows = rail_glue.inputs()[3]
    cells = rings(cut.homes, rows.__getitem__, 3)
    assert len(cells) == 110
    edges = sorted({e for _, _, bb in cells for e in bb})
    inc = [{i: bb[e] for i, (_, _, bb) in enumerate(cells) if e in bb} for e in edges]
    areas = [a for _, a, _ in cells]
    inside = {tuple(sorted(e)) for e in cut.edges}
    outside = set(cut.read_edges)
    middle = {tuple(sorted(d)) for i in cut.inner for d in cut.graph.boundary[i]}
    assert not inside & outside
    assert inside | outside | middle <= set(edges)
    rig = inc, areas, [(j, 1) for j in range(len(edges))], {}
    for record in inputs:
        e = record[0][0]
        assert {tuple(sorted(d)) for d, w in e.items() if w} <= set(edges)
        field = pulse(rig, [e[d] for d in edges], 4)
        for t, (readings, _) in enumerate(field, 1):
            for j, d in enumerate(edges):
                if d in inside or (t <= 2 and d in outside) or (t <= 3 and d in middle):
                    assert record[t][0][d] == readings[j]
            # Reconstruct the held central field directly from independent electric curls.
            for i in cut.inner:
                curl_sum = 0
                for d in cut.graph.boundary[i]:
                    j = edges.index(tuple(sorted(d)))
                    curl_sum += e[d] + sum(
                        (1 if d[0] < d[1] else -1) * field[r][0][j]
                        for r in range(t - 1)
                    )
                assert -curl_sum / (9 * cut.graph.area[i]) == record[t][1][i]


def serial(a):
    return [str(x) for x in a]


def balanced(cut):
    """Hold out both sides of BK on three launches from the balanced-signal instrument."""
    from ...openwave.row_26 import face_derivative as fd

    data = json.loads(fd.OUT.read_bytes())
    assert data["manifest"] == cut.meta["manifest_sha256"]
    cut.meta["inputs"]["face_derivative.json"] = digest(fd.OUT)
    out = []
    for ref in data["trials"]:
        level = ref["level"]
        p, labels, e, pairs, bk, taps, gx = fd.setup(level)
        pilot = fd.bs.pw.iw.wave.link(7772, 7775)
        assert tuple(sorted(pilot)) in cut.read_edges
        assert not {tuple(sorted(d)) for d in taps + [gx]} & set(cut.read_edges)
        fd.bs.launch(p, labels, e, [F()] * len(p.chart.area), pairs)
        trace = cut.follow(e)
        packets, _, _ = cut.check(trace)
        faces = [cut.graph.index[d] for d in (bk, bk[::-1])]
        for key, view in cut.views.items():
            packet = packets[key]
            pred = cut.forecast(view.invert(packet), packet[:36, :])
            responses = [
                9 * cut.graph.area[i] * sum(v**2 for v in pred[i, :3]) for i in faces
            ]
            assert serial(responses) == ref["inferred"]
            assert [
                serial([3 * cut.graph.area[i] * pred[i, t] for i in faces])
                for t in range(3)
            ] == ref["held_b"][1:]
        if level == 0:
            origin = responses
        difference = F(level * (3898 + level), 59049)
        assert all(x - y == difference for x, y in zip(responses, origin, strict=True))
        out.append(
            {
                "launch": level,
                "both_responses": serial(responses),
                "change_each": str(difference),
                "exterior_values": serial(packets["left"][:36, :]),
                "oriented_changes": {k: serial(v[36:, :]) for k, v in packets.items()},
            }
        )
    return out


def make(verify=False):
    cut = Cut(verify)
    g = cut.graph
    answers = []
    controls = []
    sharp = {k: [] for k in PANELS}

    def challenge(label, word, turns):
        trace = cut.follow(cut.opening(word, turns))
        packets, actual, held = cut.check(trace)
        assert actual == cut.inc * cut.paths.T * sy.Matrix(word) + cut.lap * turns
        controls.append(trace)
        answers.append(
            {
                "preparation": label,
                "charges": list(map(int, word)),
                "turns": list(map(int, turns)),
                "curls": list(map(int, actual)),
                "exterior_values": serial(packets["left"][:36, :]),
                "oriented_changes": {k: serial(v[36:, :]) for k, v in packets.items()},
                "third_and_fourth": [serial(held[:, j]) for j in (2, 3)],
            }
        )
        return packets

    for j, label in enumerate(LABELS):
        packets = challenge(label, sy.eye(11)[:, j], ZERO)
        for k, data in packets.items():
            # The common value and first oriented readings all vanish.
            assert data[:45, :].is_zero_matrix
            sharp[k].append(tuple(data[45:53, :]))
    for i in range(17):
        challenge("unit turn " + str(i), sy.zeros(11, 1), sy.eye(17)[:, i])
    for j, label in enumerate(LABELS):
        turns = sy.Matrix([((i + 2) * (j + 5) % 17) - 8 for i in range(17)])
        challenge("masked " + label, sy.eye(11)[:, j], turns)
    # Include pure exterior drive outside the integer masking model.
    drive = cut.opening([0] * 11)
    for j, i in enumerate(cut.outer):
        for d in g.boundary[i]:
            fb.add(drive, d, j % 5 - 2)
    trace = cut.follow(drive)
    _, m, _ = cut.check(trace)
    assert any(m)
    controls.append(trace)
    if verify:
        replay_independent(cut, controls)
    gap = {
        k: min(
            max(abs(x - y) for x, y in zip(p, q, strict=True))
            for i, p in enumerate(rows)
            for q in rows[:i]
        )
        for k, rows in sharp.items()
    }
    return {
        "scope": "2a. Simulated terminal field readout. Zero initial magnetic contribution. Two exterior visits after the baseline. Material held. Common value reports and distinct oriented probes.",
        "source": cut.meta,
        "order": LABELS,
        "inner_and_ring": SEED,
        "outer": [g.boundary[i][0] for i in cut.outer],
        "outer_links": len(cut.read_edges),
        "panels": {
            label: {
                "crossings": view.edges,
                "independent": view.independent,
                "integer_reader_norm": int(view.norm),
                "unmasked_max_norm_gap": str(gap[label]),
            }
            for label, view in cut.views.items()
        },
        "core_to_ring_rank": 6,
        "ring_to_outer_rank": 10,
        "outer_to_next_rank": 18,
        "visits_ahead": [1, 2],
        "terminal_runs": len(controls),
        "held_central_values_per_panel": len(controls) * 2 * 6,
        "held_link_changes_per_panel": len(controls) * 2 * 10,
        "raw_error_sufficient_strict": "1/8676",
        "rounded_grid": SCALE,
        "additional_BK_checks_including_outer_pilot": balanced(cut),
        "cases": answers,
        "external_control_curls": list(map(int, m)),
        "verification": "--verify-mount checks the guide against the mounted archive and independently invokes the Collider pulses on 110 traced faces.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))

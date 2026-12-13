"""Keep both endpoint and signed circulation on every possible history."""

import argparse
from collections import defaultdict
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ..work.rule import exchange
from ..work.source_check import PINS, RELEASE, SEED, sphere

CAP = 36
LABELS = {4: "upper", 1: "colour", 5: "lower"}
STAY, MOVE = (1 - 1j) / 2, (1 + 1j) / 2
REFERENCE = (1, 3, 0, 4)
EXTERIOR = {4: (4, 4, 4), 1: (5, 1, 1), 5: (1, 1, 1)}


def canonical(w):
    w = tuple(w)
    return min(x[i:] + x[:i] for i in range(len(w)) for x in (w, w[::-1]))


def source(mounted):
    graph, _, _, _ = sphere(1, mounted)
    n = nx.girth(graph)
    loops = sorted(canonical(w) for w in nx.simple_cycles(graph, length_bound=n))
    rim = loops[0]
    assert len(loops) == 7 and rim == (1, 18, 28, 66, 25)
    assert all(graph.has_edge(i, j) for i, j in pairwise(REFERENCE))
    assert set(REFERENCE) & set(rim) == {1}
    return dict(
        release=RELEASE,
        seed=SEED,
        level=1,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        shortest=len(rim),
        count=len(loops),
        rim=list(rim),
    )


def reference(label):
    """The exterior readings stay fixed. All unused ports have zero flux."""
    f = CHARGE_THIRDS[label]
    values = [f]
    for x in EXTERIOR[label]:
        f += CHARGE_THIRDS[x]
        values.append(f)
    assert f == 0
    return values[:-1]


def check(key, label):
    site, fields = key
    q = CHARGE_THIRDS[label]
    assert all(f * f <= CAP for f in fields)
    assert all(
        f - fields[j - 1] + q * (j == 0) == q * (site == j)
        for j, f in enumerate(fields)
    )


def choices(key, label, j):
    """One paid half visit, using the orientation j to j+1 modulo the rim."""
    site, fields = key
    peer = (j + 1) % len(fields)
    if site not in (j, peer):
        yield key, 1, "."
        return
    a, b = (label, 0) if j == site else (0, label)
    f = fields[j]
    out = exchange(a, b, f, CAP - f * f)
    if not out.admitted:
        raise ArithmeticError("A capacity boundary would alter the experiment")
    yield key, STAY, "s"
    new = list(fields)
    new[j] = out.term.flux
    assert out.reserve + new[j] ** 2 == CAP
    other = (peer if j == site else j, tuple(new))
    check(other, label)
    yield other, MOVE, "m"


def histories(label, m, n=5):
    """No probability cuts or position-only identification of histories."""
    rows = [((0, (m,) * n), 1, "")]
    for j in range(n):
        rows = [
            (target, z * gain, route + action)
            for key, z, route in rows
            for target, gain, action in choices(key, label, j)
        ]
    return rows


def sweep(label, arms, pointer=False, n=5):
    """Input weights are amplitudes before common normalization."""
    out = defaultdict(complex)
    for m, phase in arms.items():
        for key, z, _ in histories(label, m, n):
            out[key, m if pointer else None] += z * phase
    return out


def squared(z):
    return z.real**2 + z.imag**2


def read(label, arms, pointer=False, n=5):
    state = sweep(label, arms, pointer, n)
    norm = sum(squared(z) for z in arms.values())
    p = [0.0] * n
    for ((j, _), _), z in state.items():
        p[j] += squared(z) / norm
    assert sum(p) == 1
    return p


def echo(label, copy):
    """Invert a sharp launch using three copies of each half visit in reverse order."""
    state = defaultdict(complex)
    for (key, _), z in sweep(label, {0: 1}).items():
        state[key, key[1][0] if copy else None] += z
    for j in reversed(range(5)):
        for _ in range(3):
            out = defaultdict(complex)
            for (key, mark), z in state.items():
                for new, gain, _ in choices(key, label, j):
                    out[new, mark] += gain * z
            state = out
    assert sum(squared(z) for z in state.values()) == 1
    return sum(squared(z) for (key, _), z in state.items() if key == (0, (0,) * 5))


def record(label, rim):
    rows = []
    for (site, fields), z, route in histories(label, 0):
        rows.append(
            [
                route,
                rim[site],
                list(fields),
                [CAP - x * x for x in fields],
                z.real,
                z.imag,
            ]
        )
    controls = {}
    for d in (1, -3):
        controls[str(d)] = dict(
            plus=read(label, {0: 1, d: 1}),
            minus=read(label, {0: 1, d: -1}),
            copied=read(label, {0: 1, d: 1}, True),
            quadrature=read(label, {0: 1, d: 1j}),
            reverse_direction=read(label, {0: 1, -d: 1j}),
            three_sectors=read(label, {-d: 1 - 1j, 0: 2, d: 1 + 1j}),
            three_reversed=read(label, {d: 1 - 1j, 0: 2, -d: 1 + 1j}),
            three_copied=read(label, {-d: 1 - 1j, 0: 2, d: 1 + 1j}, True),
        )
    return dict(
        q=CHARGE_THIRDS[label],
        held_labels=list(EXTERIOR[label]),
        held_flux=reference(label),
        sharp_paths=rows,
        sharp=read(label, {0: 1}),
        launch_controls=controls,
        reverse=echo(label, False),
        reverse_after_link_copy=echo(label, True),
    )


def report(mounted=False):
    chart = source(mounted)
    return dict(
        source=chart,
        capacity_per_link=CAP,
        held_path=list(REFERENCE),
        path_columns=["visits", "receiver", "flux", "reserve", "real", "imag"],
        predictions={
            name: record(label, chart["rim"]) for label, name in LABELS.items()
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    data = report(parser.parse_args().mounted)
    Path(__file__).with_name("result.json").write_text(
        json.dumps(data, indent=2) + "\n"
    )

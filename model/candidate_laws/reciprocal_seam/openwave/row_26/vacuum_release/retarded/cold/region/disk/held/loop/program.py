"""Closed charged bookings and a reversible c2 magnetic hold."""

import argparse
import json
import subprocess
from collections import Counter, deque
from fractions import Fraction as Q
from functools import cache
from itertools import pairwise, product
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release.mesh import (
    U,
    V,
)

HERE = Path(__file__).resolve().parent
COLUMNS = HERE.parents[8] / "particles/standard_model/quark_flavour/columns.mjs"
ORIGIN = (0, 0)
TAG, PARK, LOWER = (17, 2), (16, 1), (19, 1)
STAR = {TAG: 1, LOWER: 5, (20, -1): 2, (20, 2): 3}
EXCLUDE = (set(STAR) - {TAG}) | {PARK}
UNIT = {ORIGIN: 1}


def native():
    table = json.loads(subprocess.check_output(["node", str(COLUMNS)]))
    for a, b in product(range(7), repeat=2):
        t = swap_term(a, b)
        assert table["exchange"][a][b] == [
            dict(
                left=t.left,
                right=t.right,
                changeThirds=t.flux,
                amplitudeHalves=2 * t.amplitude,
                coin=None,
                collar=t.collar,
            )
        ]
    return {k: table[k] for k in ("reader_sha256", "wasm_sha256")}


def add(*terms):
    result = Counter()
    for factor, signal in terms:
        result.update({p: factor * v for p, v in signal.items()})
    return {p: v for p, v in result.items() if v}


def dot(a, b):
    return sum(v * b.get(p, 0) for p, v in a.items())


def lap(a):
    out = Counter()
    for (x, y), v in a.items():
        out[x, y] += 6 * v
        for i, j in U.tolist():
            out[x + i, y + j] -= v
    return {p: v for p, v in out.items() if v}


def ring(face):
    x, y = face
    return [(3 * x + i, 3 * y + j) for i, j in V.tolist()]


def edge(a, b):
    return (a, b) if a < b else (b, a)


def boundary(stream):
    out = Counter()
    for face, value in stream.items():
        r = ring(face)
        for a, b in pairwise(r + r[:1]):
            out[edge(a, b)] += value if a < b else -value
    return {p: v for p, v in out.items() if v}


def neighbours(a):
    x, y = a
    return [(x + i, y + j) for i, j in V.tolist() if (x + i) % 3 in (1, 2)]


@cache
def paths():
    # Bounded to a patch smaller than either survey period.
    todo = deque([TAG])
    parent = {TAG: None}
    while todo:
        a = todo.popleft()
        for b in neighbours(a):
            if b not in EXCLUDE and b not in parent and max(map(abs, b)) <= 144:
                parent[b] = a
                todo.append(b)
    return parent


@cache
def route(destination):
    parent = paths()
    line = [destination]
    while line[-1] != TAG:
        line.append(parent[line[-1]])
    return list(pairwise(reversed(line)))


def word(stream, retrace=False):
    bookings = []
    for face, k in sorted(stream.items()):
        r = ring(face)
        assert not set(r) & (set(STAR) | {PARK})
        # The direct edge reads Q_b - Q_a. Restore the two stocks by the other five edges.
        access = route(r[1])
        path = list(pairwise(r[1:] + r[:1]))
        lap_word = [(r[0], r[1])] + path + path[-2::-1]
        if retrace:
            lap_word = [(r[0], r[1])] * 10
        if k < 0:
            lap_word.reverse()
        bookings += access + lap_word * abs(k) + access[::-1]
    return bookings


def audit(stream, parked=False, before=None, magnetic=None, retrace=False):
    bookings = word(stream, retrace)
    start = STAR.copy()
    if parked:
        start[PARK] = start.pop(TAG)
    home = {p: p for pair in bookings for p in pair}
    identity = home.copy()
    delta = Counter()
    before = before or {}
    force = boundary(magnetic or {})
    peak = change = 0
    for a, b in bookings:
        assert b in neighbours(a) and not {a, b} & EXCLUDE
        x, y = identity[a], identity[b]
        t = swap_term(start.get(x, 4), start.get(y, 4))
        assert t.amplitude == 1 and t.collar is None
        identity[a], identity[b] = y, x
        assert (t.left, t.right) == (start.get(y, 4), start.get(x, 4))
        e = edge(a, b)
        k = t.flux if a < b else -t.flux
        old = before.get(e, 0) + delta[e]
        change += 3 * ((old + k) ** 2 - old**2) - k * force.get(e, 0)
        peak = max(peak, change)
        delta[e] += k
    assert identity == home
    assert delta == Counter({} if parked or retrace else boundary(stream))
    return dict(
        swaps=len(bookings),
        work=str(Q(change, 324)),
        peak_above_start=str(Q(peak, 324)),
    )


def slots(f, n):
    F = lap(f)
    # First write, one step, trim, n identical holds, launch removal,
    # final step and close. Adjacent writes can share one comparison.
    return (
        [(False, add((-9, f))), (True, add((9, f), (-1, F)))]
        + [(True, add((-1, F)))] * n
        + [(False, add((9, f))), (True, add((-9, f)))]
    )


def sequence(f, n):
    z, b, phase = {}, {}, Q(0)
    records = []
    for advance, pulse in slots(f, n):
        if advance:
            b = add((1, b), (-Q(1, 3), lap(z)))
            z = add((1, z), (Q(1, 3), b))
        change = -Q(dot(pulse, b), 36)
        phase += change
        z = add((1, z), (1, pulse))
        edges = boundary(z)
        work = Q(dot(edges, edges) + dot(b, b) - Q(dot(edges, boundary(b)), 3), 108)
        records.append((z, b, work, change))
    assert not z and not b
    return records, phase


def counts(period):
    """Unit source. Evolve the active c5 modes and retain the parked split."""
    k = np.arange(period) * np.pi / period
    u, v = k[:, None], k[None, :]
    lam = 4 * (np.sin(u) ** 2 + np.sin(v) ** 2 + np.sin(u - v) ** 2).ravel()[1:]
    omega = np.sqrt(lam * (1 - lam / 36))
    rot = np.exp(-2j * np.arcsin(np.sqrt(lam) / 6))
    amp = np.sqrt(lam / (36 * omega)) / period
    # The split seam has two opposite incident faces. On this torus every
    # orientation has the same summed mode powers by triangular symmetry.
    proj = (4 * np.sin(u) ** 2 * np.ones_like(v)).ravel()[1:] / (period**2 * lam)
    x = 1 - proj.sum()
    assert abs(x - (2 + 1 / period**2) / 3) < 1e-12
    power = proj / (36 * omega)
    out = {}
    for n in (0, 1, 2, 5):
        elapsed = n + 2
        ref = np.exp(
            1j * elapsed * x / 108 + np.sum(power * ((rot.conj() ** elapsed) - 1))
        )

        def active(sign):
            a = sign * (-9) * amp
            angle = 0.0
            for advance, factor in (
                [(True, 9 - lam)] + [(True, -lam)] * n + [(False, 9), (True, -9)]
            ):
                if advance:
                    a = a * rot
                kick = sign * factor * amp
                angle -= np.sum(kick * a.imag)
                a = a + kick
            assert np.vdot(a, a).real < 1e-24
            return ref * np.exp(1j * angle)

        def pair(z):
            return [(1 + z.real) / 2, (1 + z.imag) / 2]

        plus, minus, idle = active(1), active(-1), active(0)
        assert abs(plus - minus) < 1e-12 and abs(ref - idle) < 1e-12
        target = sequence(UNIT, n)[1]
        assert abs(plus / ref - np.exp(1j * float(target))) < 1e-12
        out[str(n)] = dict(
            reference=pair(idle),
            either_sign=pair(plus),
            visibility=abs(ref),
            closed_phase=str(target),
        )
    return out


def bookings(sign):
    f = {ORIGIN: sign}
    history, _ = sequence(f, 1)
    blocks = {}
    F = lap(f)
    for name, (advance, w), (z, b, work, angle) in zip(
        ("build", "trim", "hold", "release", "close"), slots(f, 1), history, strict=True
    ):
        before = boundary(add((1, z), (-1, w)))
        current = audit(w, before=before, magnetic=b)
        assert audit(w, parked=True)["work"] == "0"
        blank = audit(w, retrace=True)
        assert blank["work"] == "0" and blank["swaps"] == current["swaps"]
        blocks[name] = dict(
            step_before=advance, **current, stored=str(work), angle=str(angle)
        )
    assert history[1][:3] == history[2][:3] == ({}, add((3, F)), Q(7, 2))
    return blocks


def smooth():
    """Compile large amplitudes as run lengths. Check one lap at every used address."""
    ref = json.loads((HERE.parent / "smooth.json").read_text())["192"]["readings"]
    result = {}
    checked = set()
    for width in range(1, 16, 2):
        offset = max(0, width - 3)
        f = {
            (x - offset, y): (width**2 - x * x - x * y - y * y) ** 4
            for x, y in product(range(-2 * width, 2 * width + 1), repeat=2)
            if x * x + x * y + y * y < width**2
        }
        F = lap(f)
        assert dot(F, F) == ref[str(width)]["norm_squared"]
        for face in (set(F) | set(f)) - checked:
            for sign in (1, -1):
                for parked in (False, True):
                    audit({face: sign}, parked)
            checked.add(face)

        def cost(w):
            return sum(2 * len(route(ring(p)[1])) + 10 * abs(k) for p, k in w.items())

        costs = [cost(w) for _, w in slots(f, 1)]
        result[str(width)] = dict(
            offset=offset,
            hold_swaps=costs[2],
            build_and_close_swaps=sum(costs) - costs[2],
        )
    return result


def data():
    assert set(neighbours(LOWER)) == set(STAR) - {LOWER}
    assert PARK in neighbours(TAG) and sum(CHARGE_THIRDS[v] for v in STAR.values()) == 0
    # Every Hf for the disk test is an integer combination of these addresses.
    faces = [
        (x, y)
        for x, y in product(range(-5, 6), repeat=2)
        if x * x + x * y + y * y <= 16
    ]
    assert len(faces) == 61
    for face in faces:
        for sign in (1, -1):
            for parked in (True, False):
                audit({face: sign}, parked)
            for pair in word({face: sign}):
                assert all(x * x + x * y + y * y < (3 * 8) ** 2 for x, y in pair)
    return dict(
        native=native(),
        tested_faces=len(faces),
        smooth=smooth(),
        positive=bookings(1),
        negative=bookings(-1),
        counts={str(n): counts(n) for n in [192, 384]},
    )


def verify(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k, v in a.items():
            verify(v, b[k])
    elif isinstance(a, (float, list)):
        np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)
    else:
        assert a == b


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--verify", action="store_true")
    answer = data()
    if arg.parse_args().verify:
        verify(answer, json.loads((HERE / "readings.json").read_text()))
        print("Verified stock returns, controller work and held magnetic phase.")
    else:
        print(json.dumps(answer, indent=2, allow_nan=False))

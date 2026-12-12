"""Signed terminal work of the reserved colour under each permitted ring loading."""

import argparse
import json
from fractions import Fraction as F
from itertools import pairwise
from math import acos, factorial, exp
from pathlib import Path

import numpy as np
from scipy.sparse import diags, eye
from scipy.sparse.linalg import eigsh

from ....electric import CHARGE_THIRDS, repair_terms
from ..mobile_response import circuits as c
from ..mobile_response.drive import WORK, timer
from ..mobile_response.mixed import COLOUR, contrast
from .operator import Domain, fields

HERE = Path(__file__).resolve().parent
OUT = HERE / "records.json"
OTHER = [1557806886, 1557806887, 1557806884, *c.A]
RATES = (0.1, 0.2, 0.35, 0.5, 0.8, 1.2)
EPS = 1 / 2000
STEP = 0.125
N = 512


def authenticate():
    earlier = c.inputs()
    wire = json.loads(c.WIRING.read_bytes())
    links = {(x["a"], x["b"]) for x in wire["edges"]}
    links.update(tuple(sorted(edge)) for edge in c.rim.enrolled_edges())
    assert all(tuple(sorted(edge)) in links for edge in pairwise(OTHER))
    # Active gate sees all seven sharp labels, both directions.
    controls = []
    for tag, charge in enumerate(CHARGE_THIRDS):
        out = c.rim.swap_term(tag, 0, 0)
        back = c.rim.swap_term(out.left, out.right, out.flux)
        assert (out.left, out.right, out.flux) == (0, tag, -charge)
        assert (back.left, back.right, back.flux) == (tag, 0, 0)
        assert c.rim.swap_term(0, tag, 0).flux == charge
        guarded = any((t.left, t.right) != (tag, 0) for t in repair_terms(tag, 0, 0))
        assert guarded == (tag == 6)
        controls.append([tag, charge, guarded])
    return dict(
        release=earlier["release"],
        manifest_sha256=earlier["manifest_sha256"],
        ring_sha256=earlier["ring_sha256"],
        wiring_sha256=earlier["wiring_sha256"],
        electric_sha256=earlier["electric_sha256"],
        paths=earlier["paths"] + [OTHER],
        plan_sha256=[
            c.digest(HERE / name) for name in ("DESIGN.md", "MIXED_DESIGN.md")
        ],
        tag_charge_active_guard=controls,
    )


def loaded(mixed):
    labels, flux, _ = c.work.assemble(c.rim.load_chart(), 0, "colour")
    ring = c.rim.TARGET
    if mixed:
        c.work.shift(labels, flux, ring[:2])
    c.work.shift(labels, flux, OTHER)
    c.work.shift(labels, flux, OTHER[-2::-1])
    if not mixed:
        c.work.shift(labels, flux, ring[:2])
    key = (0, 1, 0) if mixed else (1, -1, 0)
    assert ([labels[x] for x in ring], c.rim_word(flux)) == fields(key)
    assert labels[c.A[0]] == labels[c.B[0]] == 1 and labels[c.ZERO[0]] == 4
    div = dict.fromkeys(labels, F(0))
    for (p, q), f in flux.items():
        div[p] += f
        div[q] -= f
    assert all(div[p] == CHARGE_THIRDS[m] for p, m in labels.items())
    # Every orbit has a common uniform field offset. Check the three
    # sweeps at each distinct position with zero offset. Full swaps
    # commute with adding a fixed background to all electric words.
    prices = []
    for x in range(10):
        for y in range(10) if mixed else [-1]:
            if x == y:
                continue
            tag, reading = fields((x, y, 0))
            ls, fs = labels.copy(), flux.copy()
            for k, p in enumerate(ring):
                ls[p] = tag[k]
                e, s = c.work.oriented((p, ring[(k + 1) % 10]))
                fs[e] = F(reading[k] * s)
            changes = []
            for writer in (0, 1, -1):
                armed = fs if writer == 0 else c.driven(ls, fs, c.A, writer)
                value = c.work.energy(armed)
                odd = (
                    c.work.energy(c.driven(ls, armed, c.B, 1))
                    - c.work.energy(c.driven(ls, armed, c.B, -1))
                ) / 2
                assert 9 * odd == 10 * writer - sum(reading)
                assert 18 * (
                    value - c.work.energy(fs)
                ) == 10 * writer**2 - 2 * writer * sum(reading)
                changes.append(int(9 * odd))
            prices.append([x, y, *changes])
    return prices


def isolated(dom, mixed):
    ev, v = eigsh(
        dom.h,
        k=2,
        sigma=16,
        which="LM",
        tol=1e-14,
        v0=np.random.default_rng(49).normal(size=len(dom.s)),
    )
    initial = v[dom.initial]
    acceptance = initial @ initial
    assert acceptance > 0.001
    g = v[:, 0]
    count = 10 if mixed else 1
    times = count * np.arange(4)
    # Hold the common lowest doublet after admitting the specified sharp launch.
    # Terminal readings retain both lines, including their interference.
    amp = (initial * np.exp(-1j * np.outer(times, ev))) @ v.T
    odd = -(abs(amp) ** 2 @ dom.s) / (9 * acceptance)
    hits = np.rint(WORK * odd).astype(int).tolist()
    a, b, d, h = hits
    assert abs(b - a) > 10**4
    cosine = (d - a) / (2 * (b - a)) - 1
    calibrated_count = count * timer(1)[1]
    gap = acos(cosine) / calibrated_count
    held = a + (b - a) * (2 * cosine + 1) ** 2
    assert abs(held - h) < 200
    return g, dict(
        launch=list(dom.states[dom.initial]),
        accepted_x1e11=round(WORK * float(acceptance)),
        actions=count,
        dimer_hits=timer(1)[0],
        signed_work_x1e11=hits,
        inferred_rate=round(float(gap), 7),
        held_work_x1e11=round(float(held)),
    )


def taylor(mat, limit, k):
    # Centre the finite matrix at a scalar. Its phase cancels between
    # copies. All rates propagate together by sparse matrix products.
    diagonal = mat.diagonal()
    op = (mat - eye(mat.shape[0]) * np.mean([diagonal.max(), diagonal.min()])).tocsr()
    x = limit * float(abs(op).sum(axis=1).max())
    assert exp(x) * x ** (k + 1) / factorial(k + 1) < 1e-17, (x, k)

    def evolve(w, dt):
        assert min(dt) >= 0 and max(dt) <= limit
        u = w
        for r in range(k, 0, -1):
            u = w + (op @ u) * (-1j * dt / r)
        return u

    return evolve


def pulses(dom, g, rates):
    times = STEP * (np.arange(N)[::-1] + 0.5)
    width = np.array(
        [[timer(STEP * EPS * exp(-s * t))[1] for t in times] for s in rates]
    )
    assert max(abs(np.log(width[:, -1] / width[:, -9]) - rates)) < 1e-7
    assert abs(width / (STEP * EPS) - np.exp(-np.outer(rates, times))).max() < 3e-6
    coast = taylor(dom.h, STEP / 2, 36)
    systems = [
        taylor(dom.h + diags((10 - 2 * sign * dom.s) / 18), STEP * EPS, 8)
        for sign in (1, -1)
    ]
    n = len(rates)
    wave = np.tile(g[:, None].astype(complex), (1, 2 * n))
    for w in width.T:
        d = (STEP - np.tile(w, 2)) / 2
        wave = coast(wave, d)
        for a, step in enumerate(systems):
            arm = slice(a * n, (a + 1) * n)
            wave[:, arm] = step(wave[:, arm], w)
        wave = coast(wave, d)
    prob = abs(wave) ** 2
    assert max(abs(prob.sum(axis=0) - 1)) < 1e-10
    means = np.rint(WORK * (-dom.s / 9) @ prob).astype(int).reshape(2, n).T.tolist()
    return [
        [s, a, b, round(float(contrast(F(a, WORK), F(b, WORK), COLOUR, F(1, 2000))), 7)]
        for s, (a, b) in zip(rates, means)
    ]


def collect():
    data = authenticate()
    for key, mixed in [("colour", False), ("both", True)]:
        prices = loaded(mixed)
        observations = []
        for limit in (34, 44):
            dom = Domain(mixed, limit)
            g, beat = isolated(dom, mixed)
            obs = pulses(dom, g, (0.5, 0.8) if mixed else RATES)
            observations.append((beat, obs))
        for x, y in zip(*[r[1] for r in observations]):
            assert x[0] == y[0] and max(abs(x[i] - y[i]) for i in (1, 2)) < 20
        assert abs(observations[0][0]["inferred_rate"] - beat["inferred_rate"]) < 1e-6
        data[key] = dict(
            position_and_odd_work_x9=prices, beat=beat, rate_and_odd_x1e11_and_gain=obs
        )
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = collect()
    if args.write:
        with OUT.open("x") as out:
            out.write(json.dumps(data, indent=2) + "\n")
    else:
        previous = json.loads(OUT.read_bytes())
        for key in ("colour", "both"):
            left, right = previous[key], data[key]
            for name in ("accepted_x1e11", "signed_work_x1e11", "held_work_x1e11"):
                np.testing.assert_allclose(
                    left["beat"].pop(name), right["beat"].pop(name), atol=200, rtol=0
                )
            for x, y in zip(
                left["rate_and_odd_x1e11_and_gain"],
                right["rate_and_odd_x1e11_and_gain"],
                strict=True,
            ):
                assert x[0] == y[0] and abs(x[3] - y[3]) < 5e-7
                np.testing.assert_allclose(x[1:3], y[1:3], atol=20, rtol=0)
            left.pop("rate_and_odd_x1e11_and_gain")
            right.pop("rate_and_odd_x1e11_and_gain")
        assert data == previous
    for key in ("colour", "both"):
        print(key, data[key].get("beat"))

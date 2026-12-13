"""A five-comparison charged loop echo for the 27-face catalogue aperture."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import sin
from pathlib import Path

from mpmath import mp
import networkx as nx
import numpy as np

from .. import read as tr

HERE = Path(__file__).resolve().parent
ray, ref = tr.ray, tr.ref
FACES = 27
STEPS = (-3, -2, -1, 0, 1)
SOURCES = [7, 31, 71, 114, 130, 163]


def setup():
    chart = json.loads((ray.marker.FIELD / "manifest.json").read_bytes())
    cat = json.loads(ray.marker.CAT.read_bytes())
    edges, _ = ray.marker.history(chart, cat["source"], False)
    loops = [list(map(int, f)) for f in chart["declared_faces_by_offset"]]
    c = np.zeros((len(edges), FACES), dtype=np.int64)
    for i, f in enumerate(loops):
        for a, b in zip(f, f[1:] + f[:1], strict=True):
            c[edges.index(tuple(sorted((a, b)))), i] = 1 if a < b else -1
    assert c.shape == (193, 27)
    # Exact full-column-rank proof. A seam with one remaining incidence
    # forces that face coefficient to vanish in every kernel vector.
    rest = c.copy()
    while rest.any():
        peel = [int(np.flatnonzero(row)[0]) for row in rest if abs(row).sum() == 1]
        assert peel
        rest[:, peel] = 0
    assert [
        x["edge"] for x in json.loads(ray.MODES.read_bytes())["sharp"]["strict_seams"]
    ] == SOURCES
    return edges, loops, c


def weights(c):
    # Only the face incidence enters. No observed fields or gains are fitted.
    s = 18 * np.eye(FACES, dtype=np.int64) - c.T @ c
    x = np.zeros(FACES, dtype=np.int64)
    x[6] = 1
    x[9] = -1
    y = np.zeros_like(x)
    y[[6, 9, 11, 16, 26]] = [-23, 23, 1, -1, -1]
    middle = 162 * x - s @ (s @ x + y)
    pulses = np.array([81 * x, 9 * y, middle, 9 * y, 81 * x])
    assert not (pulses @ c[SOURCES].T).any()
    return pulses


def verify(c, pulses):
    """Check all homogeneous electric and magnetic inputs and all opening edges."""
    # Pull each linear electric exposure back to the beginning. The common
    # integer denominator is 9^4. Each magnetic step uses h=1/3.
    e = np.zeros(193, dtype=np.int64)
    b = np.zeros(FACES, dtype=np.int64)
    at_release = None
    for k in reversed(range(5)):
        if k < 4:
            b = 9 * b + 3 * c.T @ e
            assert not (b % 3).any()
            e = 9 * e - c @ (b // 3)
        e += 9 ** (4 - k) * (c @ pulses[k])
        if k == 3:
            at_release = e.copy()
    assert not e.any() and not b.any()
    gain = at_release[SOURCES]
    assert list(gain) == [0, 0, 162, 0, 0, 0]
    # For each time order, both branches must have the same self phase.
    # Check the displaced trajectory closes separately for each sign.
    u = np.zeros(193, dtype=np.int64)
    v = np.zeros(FACES, dtype=np.int64)
    peak = 0
    for n, q in zip(STEPS, pulses, strict=True):
        if n == 0:
            assert list(u[SOURCES]) == list(4 * gain // 9)
        if n == 1:
            assert not u.any()
        p = 4 * c @ q
        peak = max(peak, int(abs(p).max()))
        dv = c.T @ (u + p)
        assert not (dv % 3).any()
        v -= dv // 3
        de = c @ v
        assert not (de % 3).any()
        u += de // 3
    assert not u.any() and not v.any()
    return [int(z) // 9 for z in gain], peak


def walk(g, a, b):
    dist = nx.single_source_shortest_path_length(g, b)
    route = [a]
    while route[-1] != b:
        x = route[-1]
        route.append(min(y for y in g[x] if dist.get(y) == dist[x] - 1))
    legs = list(zip(route, route[1:]))
    return legs + legs[-2::-1]


def tour(g, j, w, ring, n, c, edges):
    a, b = ring[:2]
    out = walk(g, j, a) + walk(g, w, b)
    rim = [(a, b)]
    side = [a] + ring[:0:-1]
    hops = list(zip(side, side[1:]))
    rim += hops + hops[-2::-1]
    assert len(rim) == 10
    for sign in [-1, 1]:
        start = {u: u % 7 for p in out + rim for u in p}
        start[j], start[w] = (5, 1) if sign == 1 else (1, 5)
        stock = start.copy()
        tags = {u: u for u in start}
        field = defaultdict(int)
        for x, y in out + rim + out[::-1]:
            assert g.has_edge(x, y)
            key = tuple(sorted((x, y)))
            s = 1 if x < y else -1
            z = tr.ball.swap_term(stock[x], stock[y], s * field[key])
            field[key] = s * z.flux
            stock[x], stock[y] = z.left, z.right
            tags[x], tags[y] = tags[y], tags[x]
        assert stock == start and all(x == y for x, y in tags.items())
        assert {e: u for e, u in field.items() if u} == {
            e: 4 * sign * int(z) for e, z in zip(edges, c, strict=True) if z
        }
    return dict(
        face=n,
        anchor=[a, b],
        out=len(out),
        sha256=sha256(json.dumps(out + rim).encode()).hexdigest(),
    )


def route(edges, loops, c, pulses):
    path = tr.ball.path(None)
    j, w = path["sites"][3], path["reserve"][2]
    assert [j, w, 3] in path["fields"]
    g = tr.ball.pilot.geometry()[6]
    access = json.loads((tr.HERE / "access.json").read_bytes())
    g.remove_nodes_from(access["blocked"])
    assert g.has_edge(j, w) and (j, w) not in edges
    words = []
    total = 0
    for n in range(FACES):
        if pulses[:, n].any():
            word = tour(g, j, w, loops[n], n, c[:, n], edges)
            words.append(word)
            for k in pulses[:, n]:
                if k:
                    total += 2 * (2 * word["out"] + 10 * abs(int(k)))
    return dict(split=[j, w], tours=words, full_exchanges=total)


def compare(angle):
    # T is the physical sign comparison at j, on the colour and W orders.
    labels = ref.ports()[0]
    weak = ref.parent.channel.phases()[5]
    u = tr.ball.exchange(np.pi / 4)[1:3, 1:3]
    phase = np.diag(np.exp(1j * np.array([angle, -angle])))
    answers = np.zeros((2, 3), complex)
    for k in range(3):
        t = u.conj().T @ np.diag([labels[k, k], weak]) @ u
        answers[:, k] = (t @ phase @ t)[:, 0]
    kept, rejected = [ref.home(ref.prepare() * row) for row in answers]
    np.testing.assert_allclose(kept + rejected, np.eye(3) / 3, atol=1e-14, rtol=0)
    return kept, rejected


def passive(c, prior):
    """One additional registered quadrature on the terminal detector."""
    js = ref.js
    ports, other = js.turns()
    assert other[1] == 2
    shift = js.pulse(ports[1], -15) * js.pulse(ports[2], -15)
    r = js.matrix([[1], [js.PHI], [0], [0], [0]])
    w = js.matrix([[0], [0], [0], [0], [1]])
    assert shift * r == r and shift * w == w.scalarmul(js.I)
    # The second variance is within 4e-16 of a decimal rounding boundary.
    # Resolve it on the small face Gram matrix before casting to binary64.
    ctx = mp.clone()
    ctx.dps = 40
    k, v = ctx.eigsy(ctx.matrix((c.T @ c).tolist()))
    assert 0 < k[0] and k[len(k)-1] < 36
    nu = [ctx.sqrt(x - x*x/36) for x in k]

    def variance(edge):
        weights = ctx.matrix([c[edge].tolist()])*v
        return float(9*ctx.fsum(w*w/f for w, f in zip(weights, nu, strict=True)))

    assert variance(0) == variance(54) == 0

    def rates(mu, vis):
        phi = 2 * mu / 27
        return [(1 - vis * np.cos(phi)) / 6, (1 + vis * np.sin(phi)) / 6]

    def recover(observed):
        a, b = observed
        return complex(1 - 6 * a, 6 * b - 1)

    def rnd(x):
        return round(float(x), 14)

    out = []
    for item in prior["stations"]:
        e = item["edge"]
        delta = float(Q(item["signal"]["field"]))
        var = variance(e)
        vis = np.exp(-2 * var / 729)
        for background in (0.0, -27.0, 12.25):
            ref0 = rates(background, vis)
            active = rates(background + delta, vis)
            value = 27 * np.angle(recover(active) / recover(ref0)) / 2
            assert abs(value - delta) < 1e-13
            if not background:
                assert (
                    abs((active[0] - ref0[0]) / vis - item["signal"]["per_trial"])
                    < 1e-14
                )
                out.append(
                    dict(
                        edge=e,
                        variance=rnd(var),
                        visibility=rnd(vis),
                        blank=list(map(rnd, ref0)),
                        live=list(map(rnd, active)),
                        inferred=rnd(value),
                    )
                )
    return out


def audit(root=None):
    previous = tr.audit(root)
    assert json.loads(json.dumps(previous)) == json.loads(
        (tr.HERE / "record.json").read_bytes()
    )
    edges, loops, c = setup()
    pulses = weights(c)
    gain, peak = verify(c, pulses)
    paths = route(edges, loops, c, pulses)
    data = json.loads((ray.HERE / "record.json").read_bytes())
    assert data["pulse"]["opening"] == -3 and data["pulse"]["edge"] == 71
    angle = Q(4, 54) * gain[2] * data["pulse"]["opening"]
    assert angle == -4
    kept, rejected = compare(float(angle))
    assert np.max(abs(compare(0)[1])) < 1e-14
    p = sin(4) ** 2
    np.testing.assert_allclose(rejected, np.diag([p / 3, 0, 0]), atol=1e-14, rtol=0)
    loss = rejected[:2, :2] * 1.5
    assert tr.odd(loss) < 1e-27
    mixed = tr.odd((loss + loss[::-1, ::-1]) / 2)
    assert abs(mixed - p * p / 16) < 1e-14
    # Both clock contacts have zero face incidence even during the drives.
    assert not c[[54, 0], :].any()
    return dict(
        release=previous["release"],
        manifest=previous["manifest"],
        run=previous["run"],
        transfer=ray.marker.digest(tr.HERE / "record.json"),
        aperture=data["aperture"],
        active_faces=[w["face"] for w in paths["tours"]],
        pulses=[
            dict(offset=n, turns={str(k): int(v) for k, v in enumerate(q) if v})
            for n, q in zip(STEPS, pulses, strict=True)
        ],
        routes=paths,
        passive=passive(c, previous),
        source_offsets=[4 * v for v in gain],
        peak_link_drive=peak,
        source_indices=SOURCES,
        gains=gain,
        hand=previous["stations"][0]["clock"]["rates"][2],
        relative_half_phase=str(angle),
        blank=0,
        weak_per_trial=round(p / 3, 12),
        loss_per_active=round(p / 2, 12),
        retained=ref.read_home(kept),
        odd=0,
        mixed_odd=round(mixed, 12),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    out = json.dumps(audit(args.mounted), indent=2) + "\n"
    path = HERE / "record.json"
    if args.write:
        path.write_text(out)
    assert path.read_text() == out
    print("Verified the two-arm echo and exact background cancellation.")

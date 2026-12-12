"""Two early flight records from the assisted, sign-balanced source."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import atan2, cos, sin, sqrt, tan
from pathlib import Path
import subprocess

import numpy as np

from .....electric import swap_term
from ....row_26.catalogue_source.broadcast import read as send
from ....row_29.wave_clock import commission_hand, read_hand

from . import bounds, passive

m = send.m
HERE = Path(__file__).resolve().parent
PANEL = {
    38077: (38069, 38086, 1360103528, 1360103547),
    77348: (77461, 77347, 1360241596, 1360241629),
}
H = 1 / 3


def incidence(p):
    return np.array(
        [
            [int(a == k) - int(b == k) for k in range(len(p["ids"]))]
            for a, b in zip(p["left"], p["right"], strict=True)
        ]
    )


def winding(p, C, f):
    """Place the old balanced lower/vacancy circuit on one simple six-cycle."""
    col = C[:, f]
    edges = {}
    for row in np.flatnonzero(col):
        u, _, _, v, *_ = p["taps"][row]
        if col[row] < 0:
            u, v = v, u
        assert u not in edges
        edges[u] = (v, row)
    assert p["corners"][f] == 6 == len(edges)
    rim = [min(edges)]
    order = []
    for _ in range(6):
        v, j = edges[rim[-1]]
        rim.append(v)
        order.append(j)
    assert rim[0] == rim.pop() and set(rim) == set(edges)
    prep = [(k, k - 1) for k in range(4, 0, -1)] + [(k, k - 1) for k in range(5, 1, -1)]
    lap = [(k, (k + 1) % 6) for k in range(6)] + [(k, k + 1) for k in range(4, 0, -1)]
    steps = prep + lap + prep[::-1]
    for sign in (1, -1):
        word = [1, 2, 3, 4, 5, 0]
        start = word.copy()
        flux = np.zeros(len(col), int)
        for a, b in steps[::sign]:
            t = swap_term(word[a], word[b])
            word[a], word[b] = t.left, t.right
            if (a + 1) % 6 == b:
                flux[order[a]] += t.flux * col[order[a]]
            else:
                assert (b + 1) % 6 == a
                flux[order[b]] -= t.flux * col[order[b]]
        assert word == start and np.array_equal(flux, 3 * sign * col)
    return rim


def panels():
    pairs, patches, _ = m.source_data()
    cases = json.loads((send.HERE / "readings.json").read_bytes())
    assert cases["manifest_sha256"] == m.PIN
    for d in cases["cases"]:
        pair, p = next(
            (a, b) for a, b in zip(pairs, patches, strict=True) if a[:2] == d["face"]
        )
        assert p["complete"] and p["ids"][:2] == pair[:2]
        C = incidence(p)
        pilot, gate, *listeners = PANEL[pair[0]]
        f, g = map(p["ids"].index, (pilot, gate))
        assert min(f, g) >= 6 and len(set([f, g])) == 2
        arms = [
            m.drive(p, pair, internal=True, common=True)["drive"],
            (3 * C[:, f]).tolist(),
            (3 * C[:, g]).tolist(),
        ]
        assert arms[0] == (3 * (C[:, 0] + C[:, 1])).tolist()
        yield d, p, C, f, g, listeners, arms


def magnetic(C, g, arm, step):
    # Unit-area receiver. All neighbours known on at least one end.
    assert C[:, g] @ arm == 0
    return -sum((int(t) * v for t, v in zip(C[:, g], step, strict=True)), Q()) / 3


def rays(p, owner, banned, pilot, gate):
    channels = {}
    for i, t in enumerate(p["taps"]):
        if owner not in (t[0], t[3]):
            continue
        assert {t[0], t[3]}.isdisjoint(banned)
        assert min(p["left"][i], p["right"][i]) >= 0
        sign = 1 if owner == t[0] else -1
        slot = t[1] if sign == 1 else t[4]
        assert slot not in channels
        channels[slot] = (i, sign)
    assert set(channels) == set(range(3))
    rows = [channels[i] for i in range(3)]
    a = [s * pilot[i] for i, s in rows]
    b = [s * gate[i] / 3 for i, s in rows]
    assert sum(a) == sum(b) == 0
    n = sum(x * x for x in a)
    dot = sum(x * y for x, y in zip(a, b, strict=True)) / n
    cross = (a[0] * b[1] - a[1] * b[0]) / n
    assert dot and cross
    return dict(
        owner=owner,
        contacts=[p["taps"][i][:6] for i, _ in rows],
        direct=list(map(str, a)),
        unit_return=list(map(str, b)),
        real=str(dot),
        imag_over_sqrt3=str(cross),
    )


def clocks(holders, seed):
    rng = np.random.default_rng(seed)
    result = []
    for i, x in enumerate(holders):
        h = commission_hand(x, 3, 1 + i % 2, 0.2 + 0.13 * i, rng)
        labels = [int(read_hand(h, t)["reference_intervals"]) for t in range(4)]
        assert labels == [0, 1, 2, 3]
        result.append(dict(**h, labels=labels))
    return result


def readout(X0, X1, phase, ray, mixer=1):
    """Clock and first two-lag return of the independently reversed pilot."""
    change = X1 - X0
    dj = 1.5 * cos(H) * mixer * sin(phase) * change
    d = dj * complex(float(Q(ray["real"])), sqrt(3) * float(Q(ray["imag_over_sqrt3"])))
    phase_change = atan2(tan(H) * change, 1 + tan(H) ** 2 * X0 * X1)
    return dict(
        phase_change=phase_change,
        write_change=dj,
        display_turn=atan2(d.imag, 1 + d.real),
        first_echo_delay=2 * (d / (1 + d)).real,
    )


def points(d, p, C, f, g, listeners, arms):
    pr, gr = winding(p, C, f), winding(p, C, g)
    support = {
        k for j, t in enumerate(p["taps"]) if C[j, 0] or C[j, 1] for k in (t[0], t[3])
    }
    assert set(d["formed"] + [d["assisted"]["helper"]]) <= support
    assert set(pr).isdisjoint(gr) and set(pr + gr).isdisjoint(support)
    for k in (0, 1, g):
        assert all(
            min(p["left"][j], p["right"][j]) >= 0 for j in np.flatnonzero(C[:, k])
        )
    steps = [send.step(p, v) for v in arms]
    Bs, Bp = [magnetic(C, g, a, y) for a, y in zip(arms[:2], steps[:2], strict=True)]
    assert Bs > 0 and Bp > 0
    rays_out = [rays(p, j, support | set(pr + gr), *steps[1:]) for j in listeners]
    a, b = rays_out
    assert a["real"] == b["real"] and Q(a["imag_over_sqrt3"]) == -Q(
        b["imag_over_sqrt3"]
    )
    assert (
        len({k for o in rays_out for tap in o["contacts"] for k in [tap[0], tap[3]]})
        == 8
    )
    cost = Q(d["work"])
    assert Q(sum(t * t for t in arms[0]), 2 * m.KAPPA) == cost
    dw = d["assisted"]["excess_work"]
    dp = dw / float(cost)
    assert abs(dp - d["assisted"]["extra_probability"]) < 1e-15
    p0 = (1 - d["visibility"]) / 2
    loss = 2 * sin(float(Bs) / 12) ** 2
    contrast = -dp * loss
    assert -1e-4 < contrast < 0
    # Both launch arms for the reverse flight have complete adjacent faces.
    Bs_rev = magnetic(C, f, arms[0], steps[0])
    Bp_rev = magnetic(C, f, arms[2], steps[2])
    assert Bp == Bp_rev and Bs_rev > 0
    reciprocal = dict(
        forward=passive.compare(Bs, Bp, p0, dp),
        reverse=passive.compare(Bs_rev, Bp_rev, p0, dp),
    )
    blank = bounds.certificate(p, C, g)
    rows = []
    for n in blank["visibility_trillionths"]:
        V = n / 10**12
        x = V * (1 - p0 * loss)
        y = x + V * contrast
        left, right = [readout(x, y, float(Bp) / 6, obs) for obs in rays_out]
        flip = readout(x, y, float(Bp) / 6, a, -1)
        assert left["phase_change"] == right["phase_change"] == flip["phase_change"] < 0
        assert left["display_turn"] == -right["display_turn"]
        assert left["first_echo_delay"] == right["first_echo_delay"] > 0
        assert (
            flip["first_echo_delay"] < 0
            and flip["display_turn"] * left["display_turn"] < 0
        )
        rows.append(dict(visibility=V, parked=x, occupied=y, first=left, inverse=flip))
    return dict(
        faces=d["face"],
        initial_energy=d["energy"],
        formed=d["formed"],
        cost=str(cost),
        work=dw,
        arrival_increase=dp,
        blank_arrival=p0,
        normalized_change=contrast,
        pilot=p["ids"][f],
        meter=p["ids"][g],
        pilot_rim=pr,
        meter_rim=gr,
        source_response=str(Bs),
        pilot_response=str(Bp),
        receivers=rays_out,
        spectral=blank,
        passive=reciprocal,
        limits=rows,
        clocks=clocks([d["formed"][0], pr[0], gr[0], *listeners], p["ids"][0]),
    )


def collider(inputs):
    engine = m.LDC / "sphere-field.js"
    out = json.loads(
        subprocess.check_output(
            ["node", str(send.HERE / "field.mjs"), str(engine)],
            input=json.dumps(inputs),
            text=True,
        )
    )
    for p, bank in zip(inputs, out, strict=True):
        for v, y in zip(p["arms"], bank, strict=True):
            assert list(map(Q, y)) == send.step(p, v)


def run(full=False):
    old = json.loads((m.HERE / "readings.json").read_bytes())
    if full:
        assert m.matches(send.HERE / "readings.json", send.run(True))
    data = []
    jobs = []
    for d, p, C, f, g, listeners, arms in panels():
        data.append(points(d, p, C, f, g, listeners, arms))
        jobs.append(dict(**p, arms=arms))
    if full:
        collider(jobs)
    return dict(
        release=m.RELEASE,
        run=m.RUN,
        manifest_sha256=m.PIN,
        parent_sha256=sha256((send.HERE / "readings.json").read_bytes()).hexdigest(),
        engine_sha256=old["hashes"]["engine_sha256"],
        cases=data,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--full", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run(args.full)
    if args.verify:
        assert m.matches(HERE / "readings.json", result)
        print("Verified both three-count light and clock comparisons.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))

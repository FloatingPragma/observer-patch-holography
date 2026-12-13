"""Can adding a second unit of oscillator excitation predict the current slope?"""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import acos, sqrt
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.linalg import eigh, solve

from .. import measure as ring
from .....dressed_charge.circuit import one_mode
from .bound import certify
from . import angle
from ..escape import measure as outside
from ..weights import measure as primary
from ...receipts import check_readings

OUTPUT = Path(__file__).with_name("readings.json")
NU = 3 * acos(2 / 3)
ALPHA = 1 / sqrt(24 * sqrt(5))


def surroundings(geometry):
    """Read back the source seam on the isolated and larger charts."""
    links, _, c, area, _ = outside.topology(geometry)
    i = links.index((664, 688))
    # The first application is entirely inside the 15 central seams.
    # Every face on these seams is recorded with all its joined corners.
    for r in range(c.rows):
        if any(c[r, :3]):
            assert sum(abs(t) for t in c[r, :]) == 2
    out = {}
    for k, key in ((1, "ring"), (3, "three"), (c.cols, "enrolled")):
        active = c[:, :k]
        op = active * area[:k, :k].inv() * active.T
        x = y = sp.eye(c.rows)[:, i]
        readings = [3]
        for _ in range(3):
            x, y = y, 2 * y - x - op * y / 9
            readings.append(3 * y[i])
        a, b, d = ((op**j)[i, i] for j in (1, 2, 3))
        out[key] = dict(
            readings=list(map(str, readings)),
            moments=list(map(str, (a, b, d))),
            determinant=str(a * d - b * b),
        )
    return out


def lead(collider=None):
    source = outside.OUT.read_bytes()
    data = json.loads(source)
    assert data["manifest_sha256"] == ring.t.native.MANIFEST
    geometry = data["geometry"]
    if collider:
        assert geometry == outside.archive(collider)
        primary.columns(collider)
    sites = geometry["faces"][0][0] + [667, 999, 1019, 971, 647, 691]
    assert sites[:6] == [664, 996, 1016, 968, 644, 688]
    links = {
        outside.edge(a, b)
        for f in geometry["faces"]
        for r in f
        for a, b in outside.sides(r)
    }
    links -= set(map(tuple, geometry["missing"]))
    assert all(outside.edge(sites[i], sites[j]) in links for i, j in ring.t.EDGES)
    assert (data["labels"]["664"], data["labels"]["688"]) == (5, 4)
    home = [6, 4, 4, 4, 4, 0, 1, 4, 1, 4, 1, 4]
    # One eligible seam, independently of dispatch. The other ordinary
    # contacts are quiet before and after both supported orders.
    assert [
        (i, j) for i, j in ring.t.EDGES if len(ring.repair_terms(home[i], home[j])) > 1
    ] == [(5, 0)]
    events = []
    for t in ring.repair_terms(home[5], home[0]):
        labels = home.copy()
        labels[5], labels[0] = t.left, t.right
        assert all(
            len(ring.repair_terms(labels[i], labels[j])) == 1 for i, j in ring.t.EDGES
        )
        j = labels.index(5)
        assert (j, t.flux) in ((0, 0), (5, -3))
        g0, g1 = (ring.stationary(k, (0, 2, 4)) for k in (0, j))
        curl = [
            x + (i == 5) * t.flux - y
            for i, (x, y) in enumerate(zip(g0, g1, strict=True))
        ]
        assert curl == [F(t.flux, 6)] * 6 + [0] * 6
        events.append(
            dict(coin=t.collar[0], seat=j, write=t.flux, amplitude=str(t.amplitude))
        )
    assert len(events) == 4 and all(F(v["amplitude"]) ** 2 == F(1, 4) for v in events)
    return dict(
        lead=data["lead"],
        surroundings=surroundings(geometry),
        geometry_sha256=sha256(source).hexdigest(),
        sites=[x + data["base"] for x in sites],
        home=home,
        events=events,
    )


def stationary(collider=None):
    if collider:
        ring.t.archive(collider)
    receipt = ring.OUT.read_bytes()
    data = json.loads(receipt)
    assert data["manifest_sha256"] == ring.t.native.MANIFEST
    assert data["sites"] == ring.t.SITES
    preset = data["cases"]["024"]["vacancy_control"]
    assert preset == [5, 0, 0, 0, 0, 0, 1, 4, 1, 4, 1, 4]
    fields = [ring.stationary(i, (0, 2, 4)) for i in range(6)]
    assert list(map(str, fields[0])) == data["cases"]["024"]["initial"]
    hops = []
    for i, e in enumerate(fields):
        stock = preset.copy()
        stock[0], stock[i] = stock[i], stock[0]
        j = (i + 1) % 6
        assert ring.t.tags(e) == tuple(ring.t.Q[x] for x in stock)
        term = ring.t.swap_term(stock[i], stock[j])
        upper = ring.t.swap_term(5, 4)
        assert (upper.left, upper.right, upper.flux) == (4, 5, term.flux)
        out = tuple(x + term.flux * (index == i) for index, x in enumerate(e))
        curl = tuple(x - y for x, y in zip(out, fields[j], strict=True))
        assert (term.left, term.right, term.flux) == (0, 5, 3)
        assert curl == (F(1, 2),) * 6 + (0,) * 6
        assert ring.CHART.step(e, [F(0)]) == (e, [0])
        cost = ring.t.cost(e, 0)
        assert cost == (F(7, 36) if i % 2 == 0 else F(17, 72))
        hops.append(
            dict(
                home=ring.t.SITES[i],
                to=ring.t.SITES[j],
                stationary=str(cost),
                rim=list(map(str, e[:6])),
                write=term.flux,
            )
        )
    return sha256(receipt).hexdigest(), hops


def spectrum(gain, alpha=ALPHA, size=16):
    d = one_mode(alpha, size - 1)
    step = np.kron(np.array([[0, 1], [1, 0]]), d)
    hop = -gain * (step + step.T) / 2
    skew = -gain * (step - step.T) / 2
    diag = np.tile(np.arange(size) * NU, 2) + np.repeat([0.0, 1 / 24], size) + gain
    h = hop + np.diag(diag)
    energy, modes = eigh(h)
    results = []
    for n in range(3):
        e = energy[2 * n]
        v = modes[:, 2 * n]
        cross = np.arange(2 * size) % 2 != n % 2
        v[cross] = 0.0
        v /= np.linalg.norm(v)
        z = np.zeros_like(v)
        z[cross] = solve(
            (h - e * np.eye(len(h)))[np.ix_(cross, cross)], -(skew @ v)[cross]
        )
        quick = -v @ hop @ v
        slope = quick + 2 * (skew @ v) @ z
        if alpha == ALPHA:
            certify(n, gain, e, slope, v, z, quick)
        potential = float(v[size:] @ v[size:]) / 24
        from_move = abs(v[size:] @ one_mode(-ALPHA, size - 1)[:, 0]) ** 2 / 3
        from_stay = v[0] ** 2 / 3
        results.append(
            dict(
                band=n,
                energy=round(float(e), 10),
                contact=round(float(gain - quick), 10),
                potential=round(potential, 10),
                radiation=round(float(e - potential - gain + quick), 10),
                stay=round(float(from_stay), 12),
                move=round(float(from_move), 12),
                slope=round(float(slope), 10),
            )
        )
    return results


def read(lines):
    c, b, a = (r["slope"] for r in lines)
    e, f, g = (r["energy"] for r in lines)
    d1, d2 = f - e, g - e
    if abs(c - b) < 1e-9:
        return None
    inferred = d1 * b / (c - b)
    forecast = d1 * b * c / (d1 * b + d2 * (c - b))
    return dict(
        first_gap=round(d1, 9),
        second_gap=round(d2, 9),
        inferred_from_first=round(inferred, 6),
        inferred_from_second=round(d2 * a / (c - a), 6),
        predicted_slope=round(forecast, 9),
        miss=round(forecast - a, 9),
    )


def shape(lines):
    def bend(xs):
        a, b, c = xs
        return c - 2 * b + a

    values = {
        key: bend([F(str(row[key])) for row in lines])
        for key in ("contact", "potential", "radiation")
    }
    values["inverse_slope"] = bend([1 / F(str(row["slope"])) for row in lines])
    # Include full-space residual, reading and reporting errors.
    assert all(
        values[key] < -4 * F(1, 50_000_000)
        for key in ("contact", "potential", "radiation")
    )
    assert values["inverse_slope"] > F(1, 2000)
    return {k: round(float(x), 12) for k, x in values.items()}


def resolution(lines, eps=F(1, 100000)):
    c, b, a = (F(str(r["slope"])) for r in lines)
    e, f, g = (F(str(r["energy"])) for r in lines)
    # The forecast increases with b and d1, decreases with c and d2.
    c, b, a = c + eps, b - eps, a + eps
    d1, d2 = f - e - 2 * eps, g - e + 2 * eps
    assert c > b > 0 and d2 > d1 > 0
    worst = d1 * b * c / (d1 * b + d2 * (c - b)) - a
    assert worst > F(1, 5000)
    return round(float(worst), 9)


def run(collider=None):
    digest, hops = stationary(collider)
    panels = []
    for gain in (1.0, 0.5):
        lines = spectrum(gain)
        control = spectrum(gain, alpha=0)
        assert read(control) is None
        prob = angle.acquire(gain)
        decoding = angle.decode(prob, gain)
        assert (
            max(abs(v - r["slope"]) for r, v in zip(lines, decoding, strict=True))
            < 1e-7
        )
        panels.append(
            dict(
                gain=gain,
                lines=lines,
                comparison=read(lines),
                fixed_oscillator=control,
                probabilities=prob,
                second_differences=shape(lines),
                minimum_miss=resolution(lines),
            )
        )
    return dict(
        manifest_sha256=ring.t.native.MANIFEST,
        source_sha256=digest,
        opening=lead(collider),
        release="20261203-electric-seams-v1",
        run="level202-r7904",
        simulated=True,
        hops=hops,
        panels=panels,
        single_rest_energy=None,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path, nargs="?")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    actual = run(args.collider)
    if args.write:
        OUTPUT.write_text(json.dumps(actual, indent=2) + "\n")
    check_readings(actual, json.loads(OUTPUT.read_bytes()))
    print(
        "Checked the three addition lines, the second gain and the uncoupled control."
    )

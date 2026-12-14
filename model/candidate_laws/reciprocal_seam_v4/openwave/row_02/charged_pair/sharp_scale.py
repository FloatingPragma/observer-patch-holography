"""Separate charge recoil from neutral exchange on the same stationary comparison."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....runner import check
from . import displacement as m, refocus
from .meter import bounds, iv, probability

SOURCE = 3
RIGHT = slice(4, 8)


def compare(setup, tune, layers, reset, neutral=1.):
    """Read through the two delay banks. Every intermediate projection is a sign average."""
    left, right = m.delay_banks(setup, tune, m.LONG)
    forward, reverse = refocus.releases(setup, layers, reset, neutral)

    # Column i contains the unnormalized arm with the initial charge at i.
    def split(v):
        return (np.eye(8)[np.arange(112)//14, :, None]*v[:, None, :]).reshape(112, -1)

    bra, ket = split(left), split(right)
    size = 14
    tables, recoil = [], []
    x = np.arange(8)//2
    for t in (1, 2, 3):
        bra = reverse.conj().T@bra
        ket = forward@ket
        a, b = [v.reshape(8, size, 8, size) for v in (bra, ket)]
        # Final position, initial position. Only the real quadrature is needed.
        joint = np.sum(a.conj()*b, axis=(1, 3))
        if t < 3:
            tables.append(np.round((1+joint.real)/2, 11).tolist())
            kicked = np.einsum("ajik,i->ajk", b, 2*x/3-1)
            recoil.append(m.rates(np.vdot(a[RIGHT].sum(axis=2), kicked[RIGHT])))
        else:
            third = m.rates(joint[SOURCE, SOURCE])[0]
    return dict(joint=tables, recoil=recoil, third=third)


def orient(setup, tune, layers):
    """Compare staying at site 3 with moving back one cell and returning by two signs."""
    left, right = m.delay_banks(setup, tune, m.LONG)
    forward, _ = refocus.releases(setup, layers, True)
    source = slice(14*SOURCE, 14*(SOURCE+1))
    v = (forward[:, source]@right[source]).reshape(8, 14, 14)
    hop = setup[1][2]@setup[1][1]@v[1]/4
    return [m.rates(np.vdot(left[source], a)) for a in (v[SOURCE], hop)]


def band(r1, r2):
    """Positive real stay branch selected by the coherent sign. Returns are probabilities."""
    z = iv.sqrt(r1)
    p = 1-z
    if not (.49 < p.a and p.b < .51):
        raise ValueError("Unresolved sharp transfer")
    square = ((z*z+2*p*z)**2-r2)/(8*p*z)
    if square.a <= 0 or square.b > (z*z).a:
        raise ValueError("Incompatible second return")
    q = iv.sqrt(square)-p
    inertia = iv.sqrt(1-q*q)/p
    a, b = 4*square+2*p*p-1, 4*p*p-2
    third = a*a*z*z+(b*b+2*b*a)*square
    return inertia, third, iv.sqrt(square)


def shell(r1, real, inertia, push):
    """Test one positive rest phase with free energy zero and speed on this branch."""
    p = 1-iv.sqrt(r1)
    q = real-p
    s = iv.sqrt(1-q*q)
    a = p/(2*s)
    b = -a/12+q*a*a/(2*s)
    c = a/360+q*a*b/s+a**3/6
    if b.b >= 0:
        raise ValueError("No positive fourth-order match")
    readings = []
    for k in (iv.mpf(push), 2*iv.mpf(push)):
        # Half-angle form avoids subtracting two nearly equal clock readings.
        x = p*(1-iv.cos(k))
        delta = 2*iv.atan2(x, s+iv.sqrt(1-(q+x)**2))
        den = k**2-2*inertia*delta
        if den.a <= 0:
            raise ValueError("Unresolved finite-push energy")
        readings.append(dict(pitch=bounds(k), increment=bounds(delta),
                             required_rest=bounds(delta**2*inertia/den)))
    return dict(pushes=readings, fourth_order_rest=bounds(-a*a/(2*b)),
                sixth_order_residual=bounds(a*c-2*b*b))


def decode(stops, record, push):
    """Only charge signs, including the blank and the calibrated start probabilities."""
    blank = m.score(stops[0]["blank"])
    start = [row[0] for row in stops[0]["sites"]]
    if len(start) != 8 or blank.real < .019:
        raise ValueError("Missing or dark reference")
    counts = np.array([m.score(row).real for row in start])
    if counts.min() < .0008 or abs(counts.sum()-blank.real) > 2e-8:
        raise ValueError("Weak or incomplete start")
    stay, hop = map(m.score, record["orientation"])
    if min(abs(stay), abs(hop)) < .0001 or (stay/hop).real > -2:
        raise ValueError("Ambiguous spatial carrier")

    def rate(p):
        return (2*probability(p)-1)/(2*probability(start[SOURCE][0])-1)

    def interval(x):
        return [float(np.floor(float(x.a)*1e5-1e-6)/1e5),
                float(np.ceil(float(x.b)*1e5+1e-6)/1e5)]

    readings = {}
    control = [rate(x) for x in record["half_neutral"]]
    readings["half_neutral"] = [interval(x) for x in control]
    for key in ("ordinary", "reset"):
        raw = record[key]
        table = np.array(raw["joint"])
        if table.shape != (2, 8, 8) or not np.all((0 <= table) & (table <= 1)):
            raise ValueError("Invalid joint table")
        cond = (2*table-1)/counts
        if cond.min() < -.000006 or np.max(abs(cond.sum(axis=1)-1)) > .00005:
            raise ValueError("Inconsistent start bank")
        sums = cond.sum(axis=2)
        response = [-3*(m.score(r)/blank).imag for r in raw["recoil"]]
        if len(response) != 2:
            raise ValueError("Missing recoil")
        readings[key] = dict(central_flux=np.round(response, 5).tolist(),
                             arrival_sums=sums[1].round(5).tolist())
        r1, r2 = (rate(v[SOURCE, SOURCE]) for v in table)
        inertia, expected, real = band(r1, r2)
        observed = rate(raw["third"])
        readings[key].update(returns=[interval(x) for x in (r1, r2, observed)],
                             third_prediction=interval(expected))
        if key == "ordinary":
            if max(abs(sums[0]-1)) > .00005:
                raise ValueError("Inconsistent one-cycle arrivals")
            first = cond[0]
            continue
        if np.max(abs(cond[0]-first)) > .000012 or np.max(abs(sums-1)) > .00005:
            raise ValueError("Failed neutral cancellation")

        if expected.a > observed.b or expected.b < observed.a:
            raise ValueError("Missed third return")
        if abs(real+(1-iv.sqrt(r1))*(stay/hop).real/4).a > .0001:
            raise ValueError("Inconsistent stay and transfer")
        if len(control) != 3 or abs(control[0]-r1).a > 0:
            raise ValueError("Unmatched charged turn")
        readings["inertia"] = interval(inertia)
        readings["shell"] = shell(r1, real, inertia, push)
    return readings


def changed(setup, layers, tune):
    """Keep the original banks and halve neutral exchange only during the probe."""
    data = compare(setup, tune, layers, True, neutral=.5)
    return [v[SOURCE][SOURCE] for v in data["joint"]]+[data["third"]]


def inputs():
    data = Path(m.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    parent = json.loads(data)
    source = Path(m.guide.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    assert parent["setup_sha256"] == sha256(source).hexdigest()
    pushes = {}
    for row in json.loads(source)["panels"]:
        if not row["flat"]:
            result = m.guide.push.estimate(row["blank"], row["charged"])
            check(result, row["bare"])
            pushes[row["field"]] = result["push"]
    return parent, sha256(data).hexdigest(), pushes


def read(mounted=False):
    chart, _ = m.guide.wiring(mounted)
    parent, digest, pushes = inputs()
    assert parent["manifest_sha256"] == chart["manifest_sha256"]
    assert parent["arm"] == list(m.guide.PATH[2:]) and parent["donor"] == m.guide.PATH[1]
    panels = []
    for row in parent["panels"]:
        if row["width"] != m.LONG:
            continue
        f, tune, layers = row["field"], row["tune"], chart["layers"]
        setup = m.releases([f, -3-f]*5, layers, m.RATE, True)
        record = dict(ordinary=compare(setup, tune, layers, False),
                      reset=compare(setup, tune, layers, True),
                      orientation=orient(setup, tune, layers),
                      half_neutral=changed(setup, layers, tune))
        readings = decode(row["records"]["stops"], record, pushes[f])
        panels.append(dict(field=f, record=record, readings=readings))
    assert sorted(p["field"] for p in panels) == [-3, -2, -1, 0]
    return dict(manifest_sha256=chart["manifest_sha256"], displacement_sha256=digest,
                panels=panels, electron_rest_energy=None)


def verify(actual, stored):
    """Check all raw scores at the long-delay resolution, then replay the saved inference."""
    data, digest, pushes = inputs()
    check(actual["displacement_sha256"], digest)
    check(actual["manifest_sha256"], data["manifest_sha256"])
    stops = {p["field"]: p["records"]["stops"] for p in data["panels"] if p["width"] == m.LONG}
    check({**actual, "panels": []}, {**stored, "panels": []})
    for a, b in zip(actual["panels"], stored["panels"], strict=True):
        check(a["field"], b["field"])
        check(sorted(a), sorted(b))
        for row in (a, b):
            f = row["field"]
            check(decode(stops[f], row["record"], pushes[f]), row["readings"])
        check(sorted(a["record"]), sorted(b["record"]))
        for arm in ("ordinary", "reset"):
            x, y = a["record"][arm], b["record"][arm]
            check(sorted(x), sorted(y))
            for key in x:
                np.testing.assert_allclose(x[key], y[key], atol=1e-9, rtol=0)
        for key in ("orientation", "half_neutral"):
            np.testing.assert_allclose(a["record"][key], b["record"][key], atol=1e-9, rtol=0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    actual = read(args.mounted)
    out = Path(__file__).with_suffix(".json")
    if args.write:
        out.write_text(m.serialize(actual), encoding="utf-8")
    verify(actual, json.loads(out.read_bytes()))
    print(out.name, "verified")

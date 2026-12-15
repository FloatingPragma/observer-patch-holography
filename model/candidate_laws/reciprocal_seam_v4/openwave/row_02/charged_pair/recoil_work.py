"""Read the incident pulse cost and test a free recoil for every fixed position scale."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from ....runner import check
from . import displacement as m

SETS = [s for n in (1, 2) for s in combinations(range(1, 8), n)]
CUTS = (1, 3, 5)


def measure(setup, tune):
    """Two endpoint phase flips or an unread complement of a charged odd test."""
    _, swaps, _, (wn, *_), (_, _, _, u) = setup
    left, right = m.delay_banks(setup, tune, m.LONG)
    misses = []
    for j in CUTS:
        # The charged swap interchanges both the sites and their neutral slots.
        v = right.copy().reshape(8, 14, 14)
        a, b = v[j:j+2]
        even = (a+swaps[j]@b)/2
        a[:], b[:] = even, swaps[j]@even
        misses.append(m.rates(np.vdot(left, v.reshape(right.shape))))
    echoes = []
    signs = np.array([1-2*np.isin(np.arange(112)//14, s) for s in SETS])
    live = signs[:, :, None]*right
    for t in (1, 2):
        live = u@live
        bra = (left*np.exp(-1j*wn*t)).conj()
        echoes.append([m.rates(z) for z in np.sum(bra*signs[:, :, None]*live, axis=(1, 2))])
    return dict(misses=misses, echoes=echoes)


def polarize(values):
    """Recover a quadratic form in the seven positions relative to holder zero."""
    if len(values) != len(SETS):
        raise ValueError("Missing position test")
    form = np.diag(values[:7])
    for (i, j), v in zip(SETS[7:], values[7:], strict=True):
        form[i-1, j-1] = form[j-1, i-1] = (v-values[i-1]-values[j-1])/2
    return form


def positive(matrix):
    """Exact elimination on the rounded readings with a 10^-5 reserve."""
    a = [[Fraction(float(x)) for x in row] for row in matrix]
    for j in range(len(a)):
        a[j][j] -= Fraction(1, 100000)
        if a[j][j] <= 0:
            raise ValueError("Unresolved ruler bound")
        for i in range(j+1, len(a)):
            q = a[i][j]/a[j][j]
            for k in range(j+1, len(a)):
                a[i][k] -= q*a[j][k]


def read_forms(stops, record):
    result = []
    for stop, rates in zip(stops[1:3], record["echoes"], strict=True):
        z = np.array([m.score(rate)/m.score(stop["blank"]) for rate in rates])
        if max(abs(z), default=0) > 1.000001:
            raise ValueError("Invalid echo")
        result.append((polarize(-z.imag/2), polarize((1-z.real)/2)))
    return result


def decode(parent, record):
    """Infer the incident response without using an incident wave or a stationary basis."""
    m.decode(parent)
    stops = parent["stops"]
    blank = m.score(stops[0]["blank"])
    pop = np.array([(m.score(x[0])/blank).real for x in stops[0]["sites"]])
    odd = np.array([1-m.score(row)/blank for row in record["misses"]])
    if len(odd) != 3 or max(abs(odd.imag)) > 1e-6:
        raise ValueError("Invalid odd reading")
    observed = m.RATE*(pop[1:7].reshape(3, 2).sum(axis=1)-2*odd.real)

    # The sign of D uses left first. Each crossing goes from odd to even site.
    a, b = map(m.score, parent["wait"])
    d = -np.angle(a/b)/2
    w = np.hypot(m.RATE, d)
    c, s, h = np.cos(w), m.RATE*np.sin(w)/w, d*np.sin(w)/w
    (r, v), (r2, v2) = read_forms(stops, record)
    cuts = np.arange(1, 8)[:, None] > CUTS
    response = cuts.T@r@cuts
    slope = np.diag(response)
    if np.max(abs(response-np.diag(slope))) > .00002:
        raise ValueError("Crossing response is nonlocal")
    predicted = m.RATE*(c*slope/s+h*s*(pop[1:7:2]-pop[2:7:2]))/(1-s*s)
    if np.max(abs(predicted-observed)) > .00004:
        raise ValueError("Incident price mismatch")
    for a in (r, v, .94*r-r2/2, 2.2*v-v2):
        positive(a)
    return dict(crossing=slope.round(6).tolist(), incident=observed.round(6).tolist(),
                predicted=predicted.round(6).tolist(),
                max_recoil_ratio=round(float(eigvalsh(r2/2, r)[-1]), 6),
                max_square_ratio=round(float(eigvalsh(v2, v)[-1]), 6))


def read(mounted=False):
    chart, _ = m.guide.wiring(mounted)
    data = Path(m.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    parent = json.loads(data)
    assert parent["manifest_sha256"] == chart["manifest_sha256"]
    assert parent["arm"] == list(m.guide.PATH[2:])
    panels = []
    for row in parent["panels"]:
        if row["width"] != m.LONG:
            continue
        f = row["field"]
        setup = m.releases([f, -3-f]*5, chart["layers"], m.RATE, True)
        record = measure(setup, row["tune"])
        panels.append(dict(field=f, record=record, reading=decode(row["records"], record)))
    assert sorted(p["field"] for p in panels) == [-3, -2, -1, 0]
    return dict(manifest_sha256=chart["manifest_sha256"], displacement_sha256=sha256(data).hexdigest(),
                panels=panels, electron_rest_energy=None)


def verify(actual, stored):
    """Keep the parent experiment's absolute probability budget for long delays."""
    data = Path(m.__file__).with_suffix(".json").read_bytes()
    inputs = {p["field"]: p["records"] for p in json.loads(data)["panels"]
              if p["width"] == m.LONG}
    check({**actual, "panels": []}, {**stored, "panels": []})
    for a, b in zip(actual["panels"], stored["panels"], strict=True):
        check(a["field"], b["field"])
        check(sorted(a), sorted(b))
        # A last-place change in a raw echo can cross a six-decimal rounding
        # boundary. Verify each summary against the probabilities that produced it.
        for row in (a, b):
            check(decode(inputs[row["field"]], row["record"]), row["reading"])
        check(sorted(a["record"]), sorted(b["record"]))
        for key in a["record"]:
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

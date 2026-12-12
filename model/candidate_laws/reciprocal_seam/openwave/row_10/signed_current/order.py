"""Recover the weak port frame from charge frequencies, then compare the archived signs."""

import argparse
from base64 import b64decode
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import acos, degrees, log, sqrt

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from model.candidate_laws.reciprocal_seam.coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES, SPIN_SHAPE
from ..charged_tags.measure import check_equal, encode, rounded, same
from .archive import HERE, KERNEL, MANIFEST

TABLE = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
CONTRACT = "47142f2e53356f9c666491bf70c4db7a6f43ec3b7bd517f56237e36fa0317cb8"
TOL = 1e-10


def calibrations():
    library = HERE.parents[2]/"coupled"
    contract = (library/"table-contract.json").read_bytes()
    assert sha256(contract).hexdigest() == CONTRACT
    menu = [tuple((p, s) for p, s in t) for t in json.loads(contract)["trials"]]
    raw = gzip.decompress((library/"tables.bin.gz").read_bytes())
    assert sha256(raw).hexdigest() == TABLE
    corr = np.frombuffer(raw, dtype="<f8", offset=NUMERIC_OFFSET+8*PROBABILITIES).reshape(SPIN_SHAPE)
    # Only the two Z signs on the corrected arm. Both charge sectors
    # survive the traced-link rule on this diagonal observable.
    return menu, (1+corr[:, :, 2, 2, 1])/2


def geometry():
    adjacency = np.zeros((12, 12), int)
    for a, b in CELL_SEAMS:
        adjacency[a, b] = adjacency[b, a] = 1
    far = np.linalg.matrix_power(np.eye(12)+adjacency, 2) == 0
    assert np.all(far.sum(axis=1) == 1)
    return 5*np.eye(12)-adjacency, list(map(int, far.argmax(axis=1)))


def recover(menu, frequencies):
    """Query a small part of one charge table via the supplied callable."""
    laplace, anti = geometry()
    used = {}
    indices = {word: i for i, word in enumerate(menu)}

    def read(*ports):
        i = indices[tuple((p, 1) for p in ports)]
        if i not in used:
            used[i] = 1-2*float(frequencies(i))
        return used[i]

    longitudinal = np.array([read(min(p, anti[p])) for p in range(12)])
    vv = 1-longitudinal**2
    if np.min(vv) <= TOL:
        raise ValueError("unresolved single rotation")

    # A common pair of orthogonal axes on the plane transverse to the charge.
    def dot(p, q):
        assert p != anti[q] and p != q
        return read(p, anti[q])-longitudinal[p]*longitudinal[q]

    planar = {0: np.array([sqrt(vv[0]), 0])}
    for q in range(1, 12):
        if anti[q] == 0:
            continue
        a = dot(0, q)/planar[0][0]
        if vv[q]-a*a > TOL:
            planar[q] = np.array([a, sqrt(vv[q]-a*a)])
            break
    if len(planar) < 2:
        raise ValueError("collinear anchors")
    while len(planar) != 12:
        previous = len(planar)
        for k in range(12):
            if k in planar:
                continue
            for p, q in combinations(planar, 2):
                if anti[k] in (p, q):
                    continue
                basis = np.array([planar[p], planar[q]])
                if abs(np.linalg.det(basis)) > TOL:
                    planar[k] = np.linalg.solve(basis, [dot(k, p), dot(k, q)])
                    break
        if previous == len(planar):
            raise ValueError("no two visible anchors")
    a = np.stack([planar[p] for p in range(12)])
    same(np.sum(a*a, axis=1), vv, "transverse norms")
    diff = a-a[anti]
    cosine = np.sum(diff**2, axis=1)/(4*(1-longitudinal))-1
    same(cosine, cosine[0], "one angle")
    c = cosine[0]
    if not -1 < c < 1:
        raise ValueError("unresolved rotation")
    s = sqrt(1-c*c)
    xy = np.stack([-diff[:, 1], diff[:, 0]], axis=1)/(2*s)
    z = np.sum((a+a[anti])*xy, axis=1)/(2*(1-c)*np.sum(xy*xy, axis=1))
    axes = np.column_stack([xy, z])
    same(axes+axes[anti], 0, "antipodal")
    same(np.linalg.norm(axes, axis=1), 1, "unit rotations")

    def turns(frame):
        ops = []
        for ux, uy, uz in frame:
            cross = np.array([[0, -uz, uy], [uz, 0, -ux], [-uy, ux, 0]])
            ops.append(np.eye(3)+s*cross+(1-c)*(cross @ cross))
        return np.array(ops)

    def forecast(frame):
        matrices = turns(frame)
        counts = []
        for word in menu:
            normal = np.array([0., 0., 1.])
            for p, sign in word:
                normal = (matrices[p] if sign == 1 else matrices[p].T) @ normal
            counts.append((1-normal[2])/2)
        return np.array(counts)
    pred = forecast(axes)
    # A reflection in the transverse readout gives a proper change of the
    # three rotation axes with simultaneous reversal of the charge direction.
    same(forecast(axes*[1, -1, -1]), pred, "undetected orientation")
    same(axes.T @ axes, 4*np.eye(3), "weak frame")
    same(laplace @ axes, (5+sqrt(5))*axes, "measured high band")
    # The low band projector is obtained entirely from the registered cell.
    levels, basis = np.linalg.eigh(laplace)
    selected = basis[:, abs(levels-(5-sqrt(5))) < TOL]
    assert selected.shape == (12, 3)
    same(selected.T @ axes, 0, "orthogonal to low band")
    return dict(angle=degrees(acos(c)), axes=axes, used=sorted(used), pred=pred,
                wrong_z_max=float(np.max(abs(forecast(axes*[1, 1, -1])-pred))))


def study(menu, table):
    frames, predictions, held = [], [], []
    for chart, z in enumerate(table):
        found = recover(menu, lambda i: z[i])
        pred = found.pop("pred")
        unseen = sorted(set(range(len(menu)))-set(found["used"]))
        same(pred[unseen], z[unseen], "withheld Z charges")
        same(pred, z, "full table")
        assert found["wrong_z_max"] > .001
        frames.append(found)
        predictions.append(pred)
        held.append(len(unseen))
    return frames, np.asarray(predictions), sum(held)


def ordered(data):
    assert data["manifest_sha256"] == MANIFEST and data["kernel_sha256"] == KERNEL
    out = {}
    for chart, route, trial, n, hits, reassigned, record in data["rows"]:
        bits = np.unpackbits(np.frombuffer(b64decode(record, validate=True), dtype="u1"), bitorder="little")
        assert 0 < n <= len(bits) < n+8 and bits[n:].sum() == 0
        assert bits.sum() == hits and 0 <= reassigned <= n
        assert (chart, route, trial) not in out
        out[chart, route, trial] = bits[:n]
    assert sum(map(len, out.values())) == data["complete"]
    return out


def compare(archive, menu, predictions, frames):
    strata = ordered(archive)
    evidence = []
    idle = Counter()
    for (chart, route, trial), bits in strata.items():
        if not menu[trial]:
            idle["starts"] += len(bits)
            idle["equal"] += int(bits.sum())
    tally = Counter()
    for chart, route in sorted({(c, r) for c, r, t in strata}):
        for p, q in combinations(range(12), 2):
            t, u = [menu.index(((i, 1), (j, 1))) for i, j in ((p, q), (q, p))]
            delta = predictions[chart, t]-predictions[chart, u]
            if delta < 0:
                t, u, delta = u, t, -delta
            a, b = (strata.get((chart, route, trial), np.array([], dtype=int)) for trial in (t, u))
            if delta <= TOL:
                tally["symmetric"] += len(a)+len(b)
                continue
            m = min(len(a), len(b))
            tally["unmatched"] += len(a)+len(b)-2*m
            if not m:
                continue
            evidence.append(dict(chart=chart, route=route, high=t, low=u, matched=m,
                                 high_equal=int(a[:m].sum()), low_equal=int(b[:m].sum()),
                                 delta=delta, both_held=t not in frames[chart]["used"] and
                                 u not in frames[chart]["used"]))
    def evaluate(records):
        n = sum(r["matched"] for r in records)
        if not n:
            return None
        high, low = [sum(r[key] for r in records) for key in ("high_equal", "low_equal")]
        gap = (high-low)/n
        expected = sum(r["matched"]*r["delta"] for r in records)/n
        radius = sqrt(log(200)/n)
        return dict(pairs=n, high=high, low=low, contrast=gap, predicted=expected,
                    radius=radius, lower=gap-radius, upper=gap+radius,
                    resolved=gap > radius, agrees=bool(abs(gap-expected) <= radius))
    primary = evaluate(evidence)
    other = sum(len(v) for (_, _, t), v in strata.items() if len(menu[t]) < 2)
    assert 2*primary["pairs"]+other+sum(tally.values()) == archive["complete"]
    return dict(primary=primary, idle=dict(idle), excluded=dict(tally), idle_or_single=other,
                subsets=dict(both_held=evaluate([r for r in evidence if r["both_held"]]),
                             distinct=evaluate([r for r in evidence if r["route"]]),
                             partner=evaluate([r for r in evidence if not r["route"]])),
                comparisons=evidence)


def measure(archive=None):
    if not __debug__:
        raise RuntimeError("Checks require Python assertions")
    menu, table = calibrations()
    frames, predictions, held = study(menu, table)
    used = Counter(len(r["used"]) for r in frames)
    info = dict(calibration=TABLE, charts=len(table), checks=held,
                used_by_chart={str(k): v for k, v in used.items()},
                angle_range=[min(r["angle"] for r in frames), max(r["angle"] for r in frames)],
                error_below=TOL, examples={str(i): frames[i] for i in (0, 30, 31)})
    if archive:
        info.update(compare(archive, menu, predictions, frames))
    return rounded(info)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", action="store_true")
    args = parser.parse_args()
    counts = json.loads((HERE/"archive.json").read_text())
    data = measure(counts)
    path = HERE/"order.json"
    if args.save:
        with path.open("x") as target:
            target.write(encode(data))
    else:
        check_equal(data, json.loads(path.read_text()))
    print(data["used_by_chart"], "withheld", data["checks"])
    print(data["primary"])


if __name__ == "__main__":
    main()

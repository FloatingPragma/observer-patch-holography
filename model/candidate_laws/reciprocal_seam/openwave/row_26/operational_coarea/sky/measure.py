"""Short electric returns versus available angular support on the same accepted exits."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.return_area import (
    pulse,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.spectral_area import read, sky

HERE = Path(__file__).parent


def signed(c, step):
    loops = c.C.toarray()
    e = np.column_stack((loops, -loops))
    b = np.zeros((c.F, 2 * c.F))
    result = []
    for i in range(read.N):
        y = (np.tile(loops, 2) * e).sum(axis=0)
        assert np.max(abs(y[: c.F] + y[c.F :])) < 1e-11
        result.append(y[: c.F])
        if i + 1 < read.N:
            step.step(e, b)
    return np.array(result)


def solid_angles(c, d):
    raw = (c.C.T @ c.C).toarray() * np.sqrt(np.outer(d, d))
    z, u = np.linalg.eigh(raw)
    assert abs(z[0]) < 1e-10 and z[1] > 0 and z[4] > z[3] and z[-1] < 1
    assert np.linalg.norm(raw @ u - u * z) < 1e-10
    v = u[:, 1:4]
    n = v / np.linalg.norm(v, axis=1)[:, None]
    tri = c.face.reshape(-1, 3)
    assert tri.min() >= 0
    a, b, e = np.moveaxis(n[tri], 1, 0)
    det = (a * np.cross(b, e)).sum(axis=1)
    den = 1 + (a * b + b * e + e * a).sum(axis=1)
    assert den.min() > 0
    omega = 2 * np.arctan2(det, den)
    repeated = np.any(tri == np.roll(tri, 1, axis=1), axis=1)
    omega[repeated] = 0
    omega *= np.sign(omega.sum())
    assert omega[~repeated].min() > 1e-8 and abs(omega.sum() - 4 * np.pi) < 1e-10
    assert sky.ray_degree(n, tri) == 1
    return tri, omega / (4 * np.pi), z


def match(tri, omega):
    """Rows are owner triangles and columns are incident faces."""
    owners = len(omega)
    labels = tri.ravel()
    incidence = sparse.coo_matrix(
        (np.ones(len(labels)), (np.repeat(np.arange(owners), 3), labels))
    ).tocsr()
    incidence.data[:] = 1
    m, n = incidence.nonzero()
    w = np.arange(len(m))
    capacity = sparse.coo_matrix(
        (np.ones(2 * len(m)), (np.r_[m, n + owners], np.r_[w, w]))
    ).tocsr()
    coverage = incidence.T @ omega
    assert min(coverage) > 0

    def assess(area):
        assert min(area) > 0
        target = area / area.sum()
        result = linprog(
            -np.ones(len(w)), A_ub=capacity, b_ub=np.r_[omega, target], method="highs"
        )
        assert result.success
        gap = 1 + result.fun
        assert (
            min(result.x) > -1e-10
            and np.max(capacity @ result.x - np.r_[omega, target]) < 1e-10
        )
        ratios = target / coverage
        i = int(np.argmax(ratios))
        # Symmetric ties retain the first address.
        i = int(np.flatnonzero(ratios >= ratios[i] - 1e-10)[0])
        return dict(
            face=i,
            owners=np.flatnonzero(incidence[:, i].toarray().ravel()).tolist(),
            share=target[i],
            angle=coverage[i],
            bound=ratios[i],
            unmatched=max(0, gap),
        )

    return assess


def measure(c, step, closed):
    history = signed(c, step)
    d, _, raw, paired = read.trace_area(c.C, history)
    local = (np.array([read.weights(m) for m in read.WINDOWS]) @ history) * d
    np.testing.assert_allclose(raw, local.sum(axis=1), rtol=1e-8)
    tri, omega, z = solid_angles(c, d)
    test = match(tri, omega)
    return dict(
        closed=closed,
        faces=c.F,
        collapsed=int(np.count_nonzero(omega == 0)),
        first_z=z[1:5],
        corner=test(1 / d),
        filters=[test(a) for a in local],
        total=raw,
        paired_total=paired,
    )


def survey():
    path = pulse.HERE / "listen.json"
    listen = json.loads(path.read_bytes())
    build, step, hashes = pulse.collider()
    assert hashes == json.loads((pulse.HERE / "pulses.json").read_bytes())["collider"]
    assert listen["manifests"] == {str(i): h for i, h in pulse.run.MANIFESTS.items()}
    out = []
    for case in listen["panels"]:
        home = case["home"]
        wiring, peers = pulse.release({59: 1, 22: 2}[home], home)
        if case["full"]:
            wiring["enrolled"][:] = True
        records = []
        for closed in [None, *peers]:
            mask = [int(i == closed) for i in peers]
            row = next(r for r in case["rows"] if r["mask"] == mask)
            assert all(row["heard"])
            wire = (
                pulse.open_all(wiring, home)
                if closed is None
                else pulse.enroll(wiring, home, closed)
            )
            c = build(wire, observer=home)
            records.append(measure(c, step(c), closed))

        def derivative(key):
            opened, y, b, c = [r[key] for r in records]
            return opened - y - 31 / 287 * (2 * opened - b - c)

        p0, p1 = [Fraction(case["predictions"][i]["y_absent"]) for i in [0, 2]]
        out.append(
            dict(
                home=home,
                full=case["full"],
                masks=records,
                loss_per_p=derivative("total"),
                paired_loss_per_p=derivative("paired_total"),
                delta_p=str(p1 - p0),
            )
        )
    return read.portable(
        dict(
            source=sha256(path.read_bytes()).hexdigest(),
            release=listen["release"],
            manifests=listen["manifests"],
            collider=hashes,
            widths=read.WINDOWS,
            panels=out,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = survey()
    if args.verify:
        read.check(json.loads((HERE / "record.json").read_bytes()), data)
        print(
            "Checked all 16 accepted charts and 64 positive short-return comparisons."
        )
    else:
        print(json.dumps(data, indent=2))

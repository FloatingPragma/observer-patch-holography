"""Predict a whole angular mode comparison by listening to one open seam."""

import argparse
import json
from hashlib import sha256
from math import pi, sqrt
from pathlib import Path

import numpy as np

from .....receipts import matches
from ...consensus_code.instrument import JOURNALS, enroll, ordering, release, run
from ...consensus_code.optics import collider, loop
from ...optical_horizon.survey import open_all

HERE = Path(__file__).resolve().parent
WINDOW = 448
SCALE = 10**11
H = 1 / 3
PILOT = 4 * pi * sqrt(3)  # reciprocal of the regular low-frequency density
FILTERS = (0.7, 0.8, 0.9)


def exponential(history, z):
    """Value and first two derivatives of a generating series."""
    t = np.arange(len(history))
    x = np.array(history, dtype=float) * z**t
    return np.array([x.sum(), x @ t / z, x @ (t * (t - 1)) / z**2])


def width(z):
    return ((1 - z) ** 2 / (H * H * z), (1 - 1 / z**2) / H**2, 2 / (H**2 * z**3))


def predict(local, z):
    # g = h² z U(z)/(1−z). Take the second log derivative in s.
    s, sp, spp = width(z)
    x, y, w = exponential(local, z)
    assert x > 0
    first = 1 / z + 1 / (1 - z) + y / x
    second = -1 / z**2 + 1 / (1 - z) ** 2 + w / x - (y / x) ** 2
    return PILOT * s * (second - first * spp / sp) / sp**2


def measured(left, right, z, rank=1):
    # The equal constant modes cancel. The trace of B for unit loop
    # launches measures the nonconstant spectrum without mode fitting.
    s, sp, _ = width(z)
    b, db, _ = exponential(np.subtract(left, right), z)
    return PILOT * ((rank + H * b) / s - H * db / sp)


def records(ch, stepper, contacts):
    # Separate copies, one unit electric loop each, at B=0.
    # Record the magnetic trace and two adjacent loop returns on each seam.
    C = ch.C.toarray()
    E = C.copy()
    b = np.zeros((ch.F, ch.F))
    local = np.empty((len(contacts), WINDOW + 1))
    trace = np.zeros(WINDOW + 1)
    s = stepper(ch)
    for t in range(WINDOW + 1):
        if t:
            s.step(E, b)
        trace[t] = np.trace(b)
        for k, i in enumerate(contacts):
            local[k, t] = E[i] @ C[i]
    return np.rint(local * SCALE).astype(int), np.rint(trace * SCALE).astype(int)


def direct(ch):
    """Independent diagnostics, excluded from the observer forecast."""
    a = ch.C.toarray() / np.sqrt(ch.area())
    return np.linalg.eigvalsh(a.T @ a)


def diagnostic(v, w, z):
    s, _, _ = width(z)
    return PILOT * s * ((1 / (v + s) ** 2).sum() - (1 / (w + s) ** 2).sum())


def panel(level, home, full, build, stepper):
    wiring, _ = release(level, home)
    if full:
        wiring["enrolled"][:] = True
    peers = ordering(wiring, home, 0)
    original = build(open_all(wiring, home), observer=home)
    ids = [
        list(zip(original.seam_a, original.seam_b)).index(tuple(sorted([home, p])))
        for p in peers
    ]
    v = direct(original)
    local, trace = records(original, stepper, ids)
    rows = []
    for p, i, x in zip(peers, ids, local, strict=True):
        faces = np.flatnonzero(original.C.getrow(i).toarray())
        assert len(faces) == 2 and (original.area()[faces] == 1).all()
        new = build(enroll(wiring, home, p), observer=home)
        assert new.F == original.F - 1
        w = direct(new)
        _, response = records(new, stepper, [])
        trials = []
        for z in FILTERS:
            predicted = predict(x / SCALE, z)
            observed = measured(trace / SCALE, response / SCALE, z)
            check = diagnostic(v, w, z)
            assert max(abs(predicted - check), abs(observed - check)) < 1e-7
            trials.append(dict(z=z, predicted=predicted, observed=observed))
        rows.append(
            dict(
                peer=p,
                seam_index=int(i),
                launches=[
                    dict(sign=int(original.C[i, f]), sides=loop(original, f))
                    for f in faces
                ],
                electric=x.tolist(),
                magnetic_trace=response.tolist(),
                filters=trials,
            )
        )
    return dict(
        home=home,
        level=level,
        full=full,
        faces=original.F,
        magnetic_trace=trace.tolist(),
        arms=rows,
    )


def acquire():
    pw = (HERE.parent / "readings.json").read_bytes()
    earlier = json.loads(pw)
    build, stepper, digests = collider()
    assert earlier["ldc_sha256"] == digests
    assert earlier["manifests"] == {str(i): v for i, v in run.MANIFESTS.items()}
    records = [
        panel(level, home, full, build, stepper)
        for level, home in [(1, 59), (2, 22)]
        for full in (False, True)
    ]
    return dict(
        release=run.RELEASE,
        previous=sha256(pw).hexdigest(),
        manifests=run.MANIFESTS,
        journals=JOURNALS,
        collider=digests,
        count_scale=SCALE,
        last=WINDOW,
        records=records,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    data = json.loads(json.dumps(acquire()))
    if p.parse_args().verify:
        assert matches(HERE / "pulses.json", data)
        print("Both stars, 12 openings and 36 trace comparisons agree.")
    else:
        print(json.dumps(data, indent=2))

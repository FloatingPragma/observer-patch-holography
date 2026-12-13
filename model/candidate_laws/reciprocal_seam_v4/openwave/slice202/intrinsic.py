"""Calibrate the electric price with a coherent strict opening and charge reports."""

import argparse
from hashlib import sha256
import json
from math import asin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import repair_terms
from ...dynamics import Sector
from ...runner import check

HERE = Path(__file__).parent
X, Y = (5, 4, 0), (4, 5, 0)


def source(load, first, b, mirror):
    h = 0 if load == 2 else -3
    if mirror:
        h, b = -3 - h, -3 - b
    k = 1 if first else -1
    s = Sector(((0, 1), (0, 2))[::k], dict(enumerate(X)), (h, b)[::k])
    ah = s.edges.index((0, 1))
    arms = np.zeros((6, 2), complex)
    for t in repair_terms(3 * load, 6 - 3 * load, h + 3 * (load == 0)):
        i = s.words.index((t.left, t.right, 0))
        assert t.flux == s.fluxes[i][ah]
        arms[i, t.collar[0]] = float(t.amplitude)
    assert np.array_equal(arms[:, 0], arms[:, 1])
    assert np.array_equal(arms[[s.words.index(X), s.words.index(Y)], 0], [-0.5, 0.5])
    assert np.vdot(arms, arms) == 1
    return s, ah


def charges(v, lower):
    # Columns are the two sharp openings. The minus sign is common to both collars.
    x, y = v[lower].T

    def norm(a):
        return float(np.vdot(a, a).real)

    p, q = norm(x), norm(y)
    coherent = norm(x - y) / 2
    copied = (p + q) / 2
    return dict(
        sharp=[p, q], strict=coherent, marked=copied, contrast=coherent - copied
    )


def observe(load, first, b, mirror=False, calibration=None, changed=False):
    s, ah = source(load, first, b, mirror)
    gate = 1 - ah
    v = np.eye(6)[:, [s.words.index(X), s.words.index(Y)]]
    lower = np.asarray(s.words)[:, 2] == 5
    surcharge = np.maximum(0, abs(np.asarray(s.fluxes)) - 3) ** 2
    if b in (0, -1):
        assert not surcharge.any()
    if calibration is None:
        extra = np.diag(np.sum(surcharge, axis=1) / 18) if changed else 0
        visits = [expm(-1j * (s._generator(layer) + extra)) for layer in s.layers]
    else:
        g, chi = calibration
        d = np.diag(chi * np.sum(np.asarray(s.fluxes) ** 2, axis=1))
        visits = [
            expm(-1j * (d + g * (np.eye(6) - np.eye(6)[swap]))) for swap in s.swaps
        ]
    staged = v[s.swaps[gate]][s.swaps[ah]]
    assert np.all(np.asarray(s.words)[np.nonzero(staged)[0], 1] == 0)
    isolated = charges(visits[gate] @ staged, lower)
    assert abs(isolated["marked"] - 0.5) < 1e-14
    # Original Y has lower on H, so A–B then A–H puts it at A.
    p = isolated["sharp"][1]
    ratio = isolated["contrast"] / p
    g = asin(sqrt(p * (1 + ratio**2))) / sqrt(1 + ratio**2)
    isolated.update(g=g, gap=2 * g * ratio)
    results = dict(isolated=isolated)
    for label, w in (("direct", v), ("booked", v[s.swaps[gate]])):
        series = []
        for count in range(3):
            w = visits[count % 2] @ w
            series.append(charges(w, lower))
        results[label] = series
    return results


def read():
    raw = (HERE / "long_13952.json").read_bytes()
    reports = json.loads(raw)
    anchor = reports["examples"][0]
    assert anchor["owners"] == [1442341204, 1442341236, 1442341207]
    assert (
        anchor["arrival"][0][2] == 0 and anchor["priority"][0] > anchor["priority"][1]
    )
    ref = [observe(0, False, b)["isolated"] for b in (0, -1)]
    g = ref[0]["g"]
    chi = (ref[0]["gap"] - ref[1]["gap"]) / 6
    held = observe(0, False, 1)["isolated"]
    prediction = observe(0, False, 1, calibration=(g, chi))["isolated"]
    altered = observe(0, False, 1, changed=True)["isolated"]
    check(held, prediction)
    assert altered["strict"] - held["strict"] > 0.017
    records = {}
    cases = []
    for x in reports["examples"]:
        load = x["arrival"][0][2]
        first = x["priority"][0] < x["priority"][1]
        assert (
            load in (0, 2)
            and x["arrival"][1][2] == 2 - load
            and x["arrival"][2][2] == 0
        )
        labels = []
        for b in (0, -1):
            code = f"{load},{int(first)},{b}"
            if code not in records:
                base = observe(load, first, b)
                mirrored = observe(load, first, b, True)
                check(observe(load, first, b, changed=True), base)
                check(observe(load, first, b, True, changed=True), mirrored)
                check(observe(load, first, b, calibration=(g, chi)), base)
                check(observe(load, first, b, True, (g, chi)), mirrored)
                for label in ("direct", "booked"):
                    for a, r in zip(base[label], mirrored[label], strict=True):
                        np.testing.assert_allclose(
                            a["sharp"], r["sharp"], rtol=0, atol=1e-13
                        )
                        assert abs(a["contrast"] + r["contrast"]) < 1e-13
                assert (base["direct"][2]["contrast"] < 0) == (load == 2)
                assert base["booked"][2]["contrast"] > 0
                records[code] = dict(
                    load_A=load,
                    birth_first=first,
                    gate_reference=b,
                    original=base,
                    mirrored=mirrored,
                )
            labels.append(code)
        cases.append(dict(owners=x["owners"], group=x["group"], panels=labels))
    return dict(
        manifest_sha256=reports["manifest_sha256"],
        source_sha256=sha256(raw).hexdigest(),
        held=dict(
            owners=reports["examples"][0]["owners"],
            gate_reference=1,
            predicted=prediction["strict"],
            registered=held,
            changed=altered,
        ),
        exchange=g,
        electric=chi,
        cases=cases,
        panels=records,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    data = read()
    path = HERE / "intrinsic.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    check(data, json.loads(path.read_bytes()))
    print(len(data["cases"]), "triples, electric coefficient", data["electric"])

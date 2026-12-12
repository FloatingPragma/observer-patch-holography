"""Send the two-order signal into the common circulation of a catalogue pair."""

from fractions import Fraction as Q
import argparse
import json
from hashlib import sha256
from math import atanh, cos, erf, exp, sqrt
from pathlib import Path
import subprocess

import numpy as np
from scipy.special import j0

from .. import measure as m
from . import stock as helper_stocks

HERE = Path(__file__).parent
K = m.KAPPA


def step(patch, v):
    edges = list(zip(patch["left"], patch["right"], strict=True))
    curl = [0] * len(patch["corners"])
    for (a, b), e in zip(edges, v, strict=True):
        if a >= 0:
            curl[a] += e
        if b >= 0:
            curl[b] -= e
    y = [Q(-2 * x, k) for x, k in zip(curl, patch["corners"], strict=True)] + [Q(0)]
    return [e + (y[a] - y[b]) / 3 for (a, b), e in zip(edges, v, strict=True)]


def power(pair, patch, odd, even, beta, loss):
    from .....electric import swap_term

    left, right = odd["formed"]
    helper, stock = helper_stocks.verify()[tuple(pair[:2])]
    support = {row[j] for row in pair[8] for j in (0, 3)}
    by_edge = {}
    for i, row in enumerate(patch["taps"]):
        by_edge[row[0], row[3]] = i, 1
        by_edge[row[3], row[0]] = i, -1
    assert all(x in support for x in (left, right, helper))
    assert all(set(a) <= support for a in odd["bookings"] + even["bookings"])
    # Track the direct seam shift of each terminal order as well as its reset.
    for arrived in (0, 1):
        for direction in (-1, 1):
            data = {x: x % 7 for x in support}
            data[left], data[right], data[helper] = 4, 5, stock
            start = data.copy()
            flux = [0] * len(patch["taps"])
            bridge = [(left, right)] * arrived
            lend = [(right, helper)]
            for a, b in bridge + lend + even["bookings"][::direction] + lend + bridge:
                j, sgn = by_edge[a, b]
                op = swap_term(data[a], data[b])
                data[a], data[b] = op.left, op.right
                flux[j] += sgn * op.flux
            assert start == data
            assert flux == [-direction * arrived * z for z in even["drive"]]
    w = Q(sum(x * x for x in even["drive"]), 2 * K)
    dp = loss / 2
    second = float(beta) ** 2 * dp
    count = 2**53
    err = 4 * 6530 / (count * second**2)
    assert err < 0.005
    return dict(
        helper=helper,
        stock=stock,
        extra_probability=dp,
        excess_work=float(w) * dp,
        exterior_second=second,
        copies_per_arm=count,
        failure_bound=err,
    )


def chambers(pair, patch, old):
    assert patch["complete"] and pair[:2] == old["face"]
    odd = m.drive(patch, pair, internal=True)
    even = m.drive(patch, pair, internal=True, common=True)
    assert odd["formed"] == even["formed"] == tuple(old["formed"])
    a, b = odd["drive"], even["drive"]
    assert np.dot(a, b) == 0
    X = old["X"]
    lam = old["lam"]
    N = old["N"]
    H = m.energy(X, 0, lam, N)
    assert H == Q(old["energy"])
    omega = sqrt(lam * (1 - lam / 36))
    vis = exp(-9 * lam * N / (K * omega))
    nodes, w = np.polynomial.hermite.hermgauss(72)
    phases = 2 * np.pi * np.arange(128) / 128
    y = abs(X) * np.sin(phases[:, None]) / omega + sqrt(K * lam * N / omega) * nodes
    e = np.exp(6j * y / K)
    probs = np.array([abs(1 + e) ** 2, abs(1 - e) ** 2]) / 4
    mean = (probs @ w / np.sqrt(np.pi)).mean(axis=1)
    contrast = vis * j0(6 * abs(X) / (K * omega))
    np.testing.assert_allclose(
        mean, [(1 + contrast) / 2, (1 - contrast) / 2], atol=2e-15, rtol=0
    )
    assert abs(old["random_phase_transfer"] - mean[1]) < 1e-11
    support = {t[j] for t, d in zip(patch["taps"], a, strict=True) if d for j in (0, 3)}
    exterior = [
        i
        for i, t in enumerate(patch["taps"])
        if t[0] not in support
        and t[3] not in support
        and min(patch["left"][i], patch["right"][i]) >= 0
    ]
    odd_step, even_step = step(patch, a), step(patch, b)
    assert all(a[i] == b[i] == odd_step[i] == 0 for i in exterior)
    # Freeze the detector already used in the earlier comparison.
    home = old["outside_control"]["tap"]
    (k,) = [i for i in exterior if patch["taps"][i][:6] == home]
    beta = even_step[k]
    assert beta
    signal = float(beta) * (contrast - vis)
    # A sign bit at zero bias. Bound the unmeasured blank variance by 32.
    least = erf(abs(float(beta)) / 8)
    excess = (vis - contrast) * (vis + contrast)
    gap = (vis - contrast) * least
    n = 2**36
    failure_sign = 2 * exp(-n * gap**2 / 16)
    assert failure_sign < 0.005
    failure = 2 * exp(-(2**35) * signal**2 / 512)
    assert failure < 0.005
    return dict(
        face=pair[:2],
        energy=str(H),
        formed=old["formed"],
        assisted=power(pair, patch, odd, even, beta, vis - contrast),
        local_bookings=odd["bookings"],
        common_bookings=even["bookings"],
        receiver=home,
        exterior=len(exterior),
        resolved=sum(bool(even_step[i]) for i in exterior),
        response=str(beta),
        copies_per_arm=2**35,
        failure_bound=failure,
        variance_excess=float(beta) ** 2 * excess,
        sign_bias_change_min=gap,
        sign_entropy_increase_min=0.5 * excess * least**2,
        sign_modular_slope_min=gap * atanh(vis * least),
        sign_copies=n,
        sign_failure_bound=failure_sign,
        work=str(Q(int(np.dot(b, b)), 2 * K)),
        visibility=vis,
        difference=float(mean[0] - mean[1] - vis),
        outer_excess=float(beta) * (mean[0] - mean[1] - vis),
        opening_excess=0.0,
        after_one=float(beta) * vis * (cos(6 * (-X / 3) / K) - 1),
        reversed=-float(beta) * (contrast - vis),
        exterior_rows=[[i, str(even_step[i])] for i in exterior if even_step[i]],
    )


def run(full=False):
    raw = (m.HERE / "readings.json").read_bytes()
    old = json.loads(raw)
    assert old["manifest_sha256"] == m.PIN
    pairs, patches, _ = m.source_data()
    rows, inputs = [], []
    for now in old["examples"]:
        (index,) = [i for i, v in enumerate(pairs) if v[:2] == now["face"]]
        pair, patch = pairs[index], patches[index]
        rows.append(chambers(pair, patch, now))
        arms = [
            m.drive(patch, pair, internal=True, common=c)["drive"]
            for c in (False, True)
        ]
        inputs.append(dict(**patch, arms=arms))
    if full:
        helper_stocks.verify(full=True)
        assert (
            sha256((m.ARCHIVE / m.RUN / "manifest.json").read_bytes()).hexdigest()
            == m.PIN
        )
        engine = m.LDC / "sphere-field.js"
        assert sha256(engine.read_bytes()).hexdigest() == old["hashes"]["engine_sha256"]
        assert (m.LDC / "data/observer-readings/pairs.json").read_bytes() == (
            m.CAT / "pairs.json"
        ).read_bytes()
        out = json.loads(
            subprocess.check_output(
                ["node", str(HERE / "field.mjs"), str(engine)],
                input=json.dumps(inputs),
                text=True,
            )
        )
        for data, arms in zip(inputs, out, strict=True):
            for v, field in zip(data["arms"], arms, strict=True):
                assert step(data, v) == list(map(Q, field))
    return dict(
        release=m.RELEASE,
        run=m.RUN,
        manifest_sha256=m.PIN,
        source=sha256(raw).hexdigest(),
        cases=rows,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--full", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    x = run(args.full)
    if args.verify:
        assert m.matches(HERE / "readings.json", x)
        print("Verified both disjoint receivers.")
    else:
        print(json.dumps(x, indent=2, allow_nan=False))

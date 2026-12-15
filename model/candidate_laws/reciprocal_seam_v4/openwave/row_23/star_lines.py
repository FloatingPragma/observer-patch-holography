"""Signed return price and independently timed charge lines at observer D."""

from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from ...dynamics import Sector
from ..row_26 import flag_history as h
from ..row_26 import nested_screen as ref
from ..row_27 import fork_light as ports

OUT = Path(__file__).with_suffix(".json")
G = np.pi / 4
N = 23
# 00,01,10,11 conditional rates -> uniform symmetric, mixed, alternating
READER = np.array([[1.2, 0, -0.2, 0], [0, 0.5, 0.5, 0], [0, -2, 0, 3]])


def registration():
    record = json.loads(ref.reg.OUT.read_bytes())
    ref.reg.verify(record)
    names = json.loads(ref.OUT.read_bytes())["holders"]
    assert record["manifest_sha256"] == ports.MANIFEST
    row = record["records"][ref.reg.LABELS.index("G")]
    assert row["offset"] == names["G"]
    order = {}
    for p, slot in enumerate(row["slots"]):
        assert row["offers"] >> p & slot["other_offers"] >> slot["reply"] & 1
        assert slot["reverse"] == slot["rank"]
        order[slot["neighbour"]] = slot["rank"]
    assert [order[names[k]] for k in "IDH"] == [9, 10, 11]
    # Closed six-edge circuit supplies +/- flux into G from H, out to I.
    read = ports.cached(json.loads(ports.OUT.read_bytes())["ports"])
    loop = [names["G"], names["I"], 1549354419, 1549354416, 1549354372, names["H"]]
    for a, b in [*zip(loop, loop[1:]), (loop[-1], loop[0]), (names["C"], names["D"])]:
        assert (b, True) in read(a).values() and (a, True) in read(b).values()
    return names, loop


def raw(names, probe, j, *, extra=0):
    """Conditional probabilities, always counting both returns and misses."""
    arms = []
    for a, b in product((1, -1), repeat=2):
        z = (h.EYE + b * h.Y) @ (h.EYE + a * h.X)
        arm = z @ z.T
        arms.append(arm / np.trace(arm))
    data = np.zeros((4, N))
    d, g, left, right = (names[i] for i in "DGHI")
    for stock in combinations_with_replacement((1, 2, 3), 3):
        labels = {d: probe, **dict(zip((left, g, right), stock, strict=True))}
        sec = Sector([(right, g), (d, g), (left, g)], labels, [1 - j, -3, 1 + j])
        if extra:
            # Discriminator only: a nonnative surcharge when |E| reaches 4.
            sec.electric += extra * (abs(np.array(sec.fluxes)) == 4).sum(axis=1)
        assert sec.layers == ((0,), (1,), (2,))
        assert dict(zip(sec.owners, sec.exterior, strict=True)) == {
            d: 3 if probe == 4 else 0,
            g: 0,
            left: -j,
            right: j,
        }
        sites = [sec.owners.index(k) for k in (d, left, g, right)]
        keep = np.array([w[sites[0]] == probe for w in sec.words])
        assert np.array_equal(keep, np.array(sec.fluxes)[:, 1] == -3)
        indices = [
            sum((w[i] - 1) * p for i, p in zip(sites[1:], (9, 3, 1), strict=True))
            for w, yes in zip(sec.words, keep, strict=True)
            if yes
        ]
        rho = np.array(arms)[:, indices, :][:, :, indices]
        u, v, w = (expm(-1j * sec._generator(k)) for k in sec.layers)
        sweep = w @ v @ u
        z = np.eye(len(keep))[:, keep]
        for n in range(N):
            z = sweep @ z
            # Last GH commutes with D's charge detector.
            out = z[keep]
            data[:, n] += np.trace(rho @ (out.conj().T @ out), axis1=1, axis2=2).real
    return data


def price(rates):
    s, m, a = READER @ rates[:, 1]
    z = (s - a) / 4 + 1j * (2 * m - s - a) / 3
    if abs(z) < 1e-12:
        raise ValueError("No resolved fringe")
    return invert(-np.angle(1j * z)), z


def invert(angle):
    def turn(x):
        nu = np.hypot(G, x)
        return 2 * x + 4 * np.arctan(x * np.tan(nu) / nu) - angle

    return brentq(turn, -0.1, 0.1) / 4


def spectral_price(symmetric, alternating):
    a, b = (4 + 2 * np.cos(row).sum() for row in (symmetric, alternating))
    u = brentq(lambda v: v**3 + 9 * v - (a + b) / 2, 0, 1)
    phi = np.arcsin((a - b) / (12 * u**2))
    return dict(stay=u, angle=phi, chi=invert(phi) if u >= 0.5 else None)


def timing(line):
    """Cosine eigenvalues without the first two rates, unknown offset or gain."""
    d = np.diff(line[2:])
    j = np.arange(6)[None, :]

    def bank(start):
        n = np.arange(start, start + 8)[:, None]
        return (d[n - j] + d[n + j]) / 2

    a = bank(6)
    b = (bank(5) + bank(7)) / 2
    y, v = np.linalg.eig(np.linalg.lstsq(a, b, rcond=None)[0])
    assert np.all(np.isreal(y)) and max(abs(y)) < 1
    return (
        np.sort(np.arccos(y.real)),
        np.linalg.svd(a, compute_uv=False)[-1],
        np.linalg.cond(v),
    )


def prediction(chi, probe, j, odd, *, extra=0):
    """Four-location effective generator in each of the two one-sign sectors."""
    jump = 4 if probe == 5 else 1
    colours = np.array([-3 + jump, 1 + j, 1 - j])
    costs = chi * ((colours - jump) ** 2 - colours**2)
    costs += extra * (abs(colours - jump) == 4)
    sweep = np.eye(4)
    for k in range(3):
        h0 = np.diag(np.r_[costs + (2 * G if odd else 0), G])
        h0[k, k] = costs[k] + G
        h0[k, 3] = h0[3, k] = -G
        sweep = expm(-1j * h0) @ sweep
    ev = np.linalg.eigvals(sweep)
    gaps = sorted(abs(np.angle(i / j)) for i, j in combinations(ev, 2))
    return np.array(gaps)


def report():
    names, loop = registration()
    first = raw(names, 5, 0)
    chi, z = price(first)
    cases = {}
    for label, probe, j, extra in (
        ("lower", 5, 0, 0),
        ("opposed", 5, 1, 0),
        ("reverse", 5, -1, 0),
        ("upper", 4, 0, 0),
        ("extra", 5, 1, 1 / 27),
    ):
        rates = first if label == "lower" else raw(names, probe, j, extra=extra)
        case = dict(j=j, probe=probe, extra=extra, conditional=rates.tolist())
        for odd, sector in enumerate(("symmetric", "alternating")):
            measured, sigma, cond = timing(READER[2 * odd] @ rates)
            predicted = prediction(chi, probe, j, odd, extra=extra)
            np.testing.assert_allclose(measured, predicted, atol=1e-10, rtol=0)
            case[sector] = dict(
                observed=measured.tolist(),
                predicted=predicted.tolist(),
                sigma_min=sigma,
                condition=cond,
            )
        case["equal_increment_check"] = spectral_price(
            case["symmetric"]["observed"], case["alternating"]["observed"]
        )
        cases[label] = case
    return dict(
        manifest_sha256=ports.MANIFEST,
        holders={k: names[k] for k in "CDGHI"},
        loop=loop,
        visits=[3 * i - 1 for i in range(1, N + 1)],
        chi=chi,
        fringe=[z.real, z.imag],
        cases=cases,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

"""Vacuum substitution and independent exposures for the same stopped target."""

from pathlib import Path
from hashlib import sha256
import json
from math import asin, sqrt, atan2, sin
import numpy as np
from scipy.linalg import expm
from ....electric import CHARGE_THIRDS as Q, swap_term
from ..return_threshold.read import enroll
from ..return_threshold.pulses import banks
from ..triple_balance.measure import contract, transfer, pencil

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "receipt.json"
CHAIN = [1557806850, 1557806862, 1557806863, 1557806861]
HAND = [1557806898, 1557806910]


def route(p, r):
    """A full stock write then the reverse. Initial tail all vacant."""
    x = [4 + p] + [0] * r
    flux = [0] * r
    costs = []
    for way in [range(r), reversed(range(r))]:
        for i in way:
            s = swap_term(x[i], x[i + 1], flux[i])
            x[i], x[i + 1], flux[i] = s.left, s.right, s.flux
            assert s.amplitude == 1
            ys = [3 * p, *flux, 0]
            assert all(ys[j + 1] - ys[j] == Q[label] for j, label in enumerate(x))
            costs.append(sum(y * y for y in flux))
        if len(costs) == r:
            assert x == [0] * r + [4 + p] and flux == [3 * p] * r
    assert x == [4 + p] + [0] * r and flux == [0] * r
    return costs


def phase(amp, dt):
    """The two arms first return to a common kept output."""
    rows = []
    for k in range(3):
        x, y = amp(k * dt)
        rows.append([round(float(t) * 10**15) for t in banks(x, y)])
        assert len(set(banks(x, y, False))) == 1
    z = []
    for u, v, w, r in rows:
        h = complex(u - v, w - r) / (u + v)
        assert abs(abs(h) - 1) < 1e-8
        z.append(h)
    assert abs(z[1] ** 2 - z[2]) < 1e-8 and abs(z[0] - 1) < 1e-8
    clock = round(sin(dt / 2) ** 2 * 10**15)
    t = 2 * asin(sqrt(clock / 10**15))
    angle = atan2(z[1].imag, z[1].real)
    assert abs(angle) < 1.4
    return dict(rate=round(angle / t, 10), clock=clock, step=dt, pointers=rows)


def prep(p, b, a, local=0):
    # The ring return edges carry only electric price. Interior and leg
    # exposures can be repeated independently. local shifts both active
    # chambers by the number of negative weak labels in excess of one
    # common reference, equivalently by minus the local charge.
    ends = (b + 3 * p, b)
    ret = a * sum(v * v for v in ends) / 18
    h = pencil(p, b, a, 0, 0) / 18 - (ret + local * p) * np.eye(3)
    _, u = np.linalg.eigh(h)
    u = u[:, 0]
    leg = np.array([[8.5, -0.5], [-0.5, 8.5 + a * p / 2]]) + local * p * np.eye(2)
    _, v = np.linalg.eigh(leg)
    v = v[:, 0]
    assert abs(abs(u[1]) ** 2 - 1 / 3) > 0.2
    return h, ret, leg, u, v


def blank(p, b, a, r, local=0):
    h, c, w, u, v = prep(p, b, a, local)
    price = route(p, r)
    added = price[r - 1] * a / 18

    # Start in the low leg line. Project onto entrance before evacuation.
    # Both arms finish with the same stock parked. Invert the route to reset.
    def amp(t):
        same = (u @ expm(-1j * t * h) @ u) * np.exp(-1j * t * c)
        return same * v[0] * np.exp(-1j * t * added), same * (expm(-1j * t * w) @ v)[0]

    out = phase(amp, 1 / 8)
    assert abs(out["rate"] + added - v @ w @ v) < 1e-8
    return out | dict(added=added, roundtrip_x18_over_a=price)


def pickup(pair, lift, i, j, reverse=False):
    blocks = []
    for h, c, w, u, v in pair:
        full = i * np.kron(h, np.eye(2)) + j * np.kron(np.eye(3), w) + c * np.eye(6)
        blocks.append((full, np.kron(u, v)))
    (hn, n), (hp, p) = blocks
    k = np.kron(lift, np.diag([1, 0]))
    if reverse:
        hn, n, hp, p, k = hp, p, hn, n, k.T

    def amp(t):
        return p @ expm(-1j * t * hp) @ k @ n, p @ k @ expm(-1j * t * hn) @ n

    ans = phase(amp, 1)
    assert abs(ans["rate"] - (n @ hn @ n - p @ hp @ p)) < 1e-8
    return ans


def study(a, b, lift, shift=0):
    pair = [prep(p, p * b, a, shift) for p in (0, 1)]
    text = {}
    for r in (2, 3):
        vals = [blank(p, p * b, a, r, shift) for p in (0, 1)]
        d = vals[1]["rate"] - vals[0]["rate"]
        text[str(r)] = dict(
            N=vals[0],
            P=vals[1],
            corrected=round(d + vals[1]["added"], 10),
            omitted=round(d, 10),
        )
    cost = text["2"]["corrected"]
    assert abs(cost - text["3"]["corrected"]) < 1e-8
    obs = {
        name: pickup(pair, lift, i, j)
        for name, i, j in [
            ("original", 1, 0),
            ("both", 1, 1),
            ("outer_twice", 1, 2),
            ("inner_twice", 2, 1),
        ]
    }
    obs["reverse"] = pickup(pair, lift, 1, 1, True)
    plain, both, outer, inner, rev = [v["rate"] for v in obs.values()]
    ret = pair[1][1]
    assert abs(both + rev) < 1e-8 and abs(plain - cost - both) < 1e-8
    assert abs(both - cost - outer) < 1e-8
    target = round(inner - both, 9)
    assert abs(target - (both + cost + ret)) < 1e-8
    shell = np.repeat((pair[0][3] ** 2 - 1 / 3) / 3, 3)
    return dict(
        a=a,
        b=b,
        local_offset=shift,
        parking=text,
        readings=obs,
        return_P=round(ret, 10),
        target=target,
        neutral_shells=[round(float(shell[4]), 9)]
        + [round(float(shell[4 - i] + shell[4 + i]), 9) for i in range(1, 5)],
    )


def collect():
    data = enroll(None)
    path = HERE.parents[1] / "row_02/charged_recoil_grating/closed-enrollment.json"
    assert sha256(path.read_bytes()).hexdigest() == data["enrollment_sha256"]
    edges = {
        tuple(v[:2])
        for v in json.loads(path.read_bytes())[
            "oriented_gates_owner_peer_slots_rank_receipts_flux"
        ]
    }
    assert set(zip(CHAIN, CHAIN[1:])) | {tuple(HAND)} <= edges
    data["hand"] = HAND
    data["leg_route"] = CHAIN
    data["design"] = sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    data["settings"] = []
    turns = transfer([contract(p) for p in (0, 1)])
    for b, plan, hits, u in turns:
        lift = np.asarray(u) / 1296
        for a in [1, 0.5]:
            data["settings"].append(study(a, b, lift))
    data["offset_control"] = study(1, -1, lift, -0.5)
    return data


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    results = collect()
    if parser.parse_args().write:
        with RECEIPT.open("x") as f:
            f.write(json.dumps(results, indent=2) + "\n")
    assert results == json.loads(RECEIPT.read_bytes())
    for row in results["settings"] + [results["offset_control"]]:
        print(
            row["a"],
            row["b"],
            row["target"],
            row["parking"]["2"]["corrected"],
            {k: w["rate"] for k, w in row["readings"].items()},
        )

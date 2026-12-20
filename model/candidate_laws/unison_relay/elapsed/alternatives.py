"""Pre-intervention alternatives, including existence of equal phase scans."""

import json
import numpy as np
from scipy.optimize import root
from flint import acb, arb, ctx

from ...unison_reply import packet, front
from . import runs, inverse as inv

FORECAST = runs.HERE / "forecast.json"
EXTRA = runs.HERE / "extra_forecast.json"


def data():
    training = json.loads(FORECAST.read_bytes())
    if training["training"] != packet.digest(runs.BOOK) or training[
        "inverse"
    ] != packet.digest(runs.HERE / "inverse.py"):
        raise ValueError("calibration")
    return training["rows"]


def uncertain(r):
    return any(r[z][0] <= 0.99 or r[z][1] >= 1.01 for z in ("out", "back"))


def options():
    original = data()
    for seed, a, b, arm in runs.panel():
        row = original[str(seed)]
        if uncertain(row["result"]):
            yield seed, a, b, arm, row


def alternative(setup, result):
    terms, b2 = setup
    if "strips" in result:
        return arb(1) / 2, arb(3) / 2
    # Locate a candidate using the most distant cell. Certify by enclosing
    # the Jacobian inverse applied to the residual and Taylor error.
    cell = max(result["leaves"], key=lambda x: abs(x["out"][0] - 1))
    aim = inv.contrast(terms, 1, 1)[0]

    def fun(t):
        z = aim - inv.contrast(terms, *map(float, t))[0]
        return [float(z.real), float(z.imag)]

    trial = root(fun, [np.mean(cell[k]) for k in ("out", "back")], tol=1e-12)
    x, y = map(float, trial.x)
    z, u, v = inv.contrast(terms, x, y)
    det = u.real * v.imag - u.imag * v.real
    radius = arb(1) / 10**9
    rem = arb(0, 4 * radius**2)
    d = aim - z + acb(rem, rem)
    dx = (v.imag * d.real - v.real * d.imag) / det
    dy = (u.real * d.imag - u.imag * d.real) / det
    if not (abs(dx) < radius and abs(dy) < radius and abs(x - 1) > 0.01):
        raise ValueError("no alternate root", x, y, dx, dy)
    return arb(x, radius), arb(y, radius)


def setting(arm, a):
    i, t, h = arm
    peer = int(t["lab"][1, a, -1])
    m = front.field.layout(i)
    edge = m.pair.tolist().index(sorted([a, peer]))
    who = int(a > peer)
    sign = 1 if t["lo"][1, edge] > t["hi"][1, edge] else -1
    change = sign * (-1) ** who * np.pi / np.sqrt(2)
    return dict(peer=peer, edge=edge, who=who, change=change)


def forecast():
    result = {}
    with ctx.workprec(144):
        for seed, a, b, arm, row in options():
            setup, path = inv.factors(arm, a, b)
            x, y = alternative(setup, row["result"])
            if not (0 < x < 2.1 and 0 < y < 2.1):
                raise ValueError("outside search")
            initial = inv.probabilities(setup, 1, 1)
            alternate = inv.probabilities(setup, x, y)
            for p, q in zip(initial, alternate, strict=True):
                if not p.overlaps(q):
                    raise ValueError("different original signals")
            i, t, h = arm
            config = setting(arm, a)
            shifted = {key: v.copy() for key, v in t.items()}
            shifted[("lo", "hi")[config["who"]]][1, config["edge"]] += config[
                "change"
            ] * np.sqrt(6)
            test, edges = inv.factors((i, shifted, h), a, b)
            if path != edges:
                raise ValueError("trajectory")
            if "strips" in row["result"]:
                # Confirm the arrival is the last slot there, departure the first here.
                if (
                    path != [(1, a, b), (2, b, a)]
                    or t["lab"][0, a, 0] != b
                    or t["lab"][0, b, -1] != a
                ):
                    raise ValueError("mixed terms")
                mesh = front.field.layout(i)
                p = mesh.pair.tolist().index(sorted([a, b]))
                if mesh.port[p] != 1:
                    raise ValueError("not axial")
            result[str(seed)] = dict(
                origin=a,
                mid=b,
                setting=config,
                on_arrival=path[-1][1] == config["peer"],
                x=inv.bounds(x),
                y=inv.bounds(y),
                total=inv.bounds(x + y),
                nominal=inv.bounds(inv.probabilities(test, 1, 1)[0]),
                alternative=inv.bounds(inv.probabilities(test, x, y)[0]),
            )
    return dict(
        previous=packet.digest(FORECAST),
        plan=packet.digest(runs.HERE / "EXTRA_PLAN.md"),
        driver=packet.digest(runs.HERE / "alternatives.py"),
        rows=result,
    )


if __name__ == "__main__":
    print(json.dumps(forecast(), indent=1, allow_nan=False))

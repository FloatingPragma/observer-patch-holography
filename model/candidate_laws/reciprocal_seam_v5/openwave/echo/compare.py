"""Two-ended timing and electric comparisons on the v5 Level 202 overlap."""

import json
from hashlib import sha256
from math import pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics as v5
from ...research.holography.receivers import glue
from ..world.frames import admit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RUN = ROOT / "cloud/receipts/level202-r13952"
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
PLAN = "9a701c5923b1ce9e755c70e9d6f3c0ffc16612b69ea91966843ce4e63f74d5d3"
ROUTES = {
    "via_A1": (1597151118, 1597151119, 1597151117, 1597151114),
    "via_A2": (1597151118, 1597151113, 1597151115, 1597151114),
}
HOLD = (-5, -4, -2, 2, 4, 5)
FIELDS = (0, -6, 6, *HOLD)
STOPS = 10


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def registration():
    assert digest(HERE / "PLAN.md") == PLAN
    assert digest(RUN / "manifest.json") == PIN
    data = json.loads((RUN / "manifest.json").read_bytes())
    path = RUN / "catalogue/central.json"
    survey = json.loads(
        (ROOT / "research/holography/receivers/central.json").read_bytes()
    )
    assert survey["manifest_sha256"] == PIN
    assert (
        digest(path)
        == survey["central_sha256"]
        == data["files"]["level202-r13952/catalogue/central.json"]["sha256"]
    )
    links = {tuple(r["owners"]): r for r in json.loads(path.read_bytes())}
    records = {r["key"]: (r, x) for r, x in survey["report"]}
    assert admit(records) == [r["versions"] for r, x in records.values()]
    paths = {}
    for name, sites in ROUTES.items():
        priority = []
        for i in range(3):
            link = links[tuple(sorted(sites[i : i + 2]))]
            assert link["kind"] != "abstain"
            priority.append(link["depth"])
        points = np.array([records[s][1] for s in sites])
        arrivals = np.array([records[s][0]["versions"] for s in sites])
        assert np.array_equal(
            abs(points[:, None, :] - glue.ORIGINS).max(axis=2), arrivals
        )
        paths[name] = {
            "homes": sites,
            "depths": priority,
            "order": sorted(range(3), key=priority.__getitem__),
            "projected": glue.contrasts(points.T).T.tolist(),
            "local_counts": arrivals.tolist(),
        }
    return paths


def launch(order, sender, contrast, field):
    # The orientation of every link is C to T, including on the reverse run.
    edges = [(i, i + 1) for i in order]
    fields = [field if i == 1 else 0 for i in order]
    mark = {1: 4, 4: 5}[contrast]
    word = [mark if i == sender else 1 for i in range(4)]
    [(out, z)] = v5.primary(word, edges, fields).items()
    assert out[:2] == (tuple(word), tuple(fields)) and z == 1
    assert all(r[2:4] == (1, 1) and r[4] is None for r in out[2])
    panel = v5.Sector(edges, dict(enumerate(word)), fields)
    return panel, mark


def bank(order, sender, contrast, field):
    """Uninterrupted controls and one optional unread comparison per run."""
    panel, mark = launch(order, sender, contrast, field)
    steps = [expm(-1j * panel._generator(layer)) for layer in panel.layers]
    indices = [
        next(k for k, w in enumerate(panel.words) if w[i] == mark) for i in range(4)
    ]
    transfer = [np.eye(4)]
    for i in range(STOPS):
        transfer.append(steps[i % len(steps)] @ transfer[-1])
    plain = [float(abs(u[0, 0]) ** 2) for u in transfer]
    readings = {}
    for name, site in (("A", 1), ("F", 2)):
        target = indices[site]
        first = next(n for n, u in enumerate(transfer) if abs(u[target, 0]) ** 2 > 1e-9)
        probs = [float(abs(u[target, 0]) ** 2) for u in transfer[: first + 1]]
        # Insert an unrevealed yes/no comparison of the charge at the first stop.
        # If absent, the first projector is zero and the reference is unchanged.
        changed = []
        for u in transfer[first:]:
            yes = (u @ transfer[first].conj().T)[0, target] * transfer[first][target, 0]
            changed.append(float(abs(yes) ** 2 + abs(u[0, 0] - yes) ** 2))
        shifts = [v - plain[first + i] for i, v in enumerate(changed)]
        k = next(i for i, d in enumerate(shifts) if abs(d) > 1e-9)
        readings[name] = {
            "first": first,
            "outgoing": probs[-1],
            "reply": first + k,
            "change": shifts[k],
            "with_question": changed,
        }
    return {"control": plain, "mirrors": readings}


def ratio(b):
    x, y = b["mirrors"].values()
    return (
        y["outgoing"] / x["outgoing"]
        if x["first"] < y["first"]
        else x["outgoing"] / y["outgoing"]
    )


def hop(square):
    """The registered comparison at squared detuning, on the first sine lobe."""
    g = pi / 4
    w = sqrt(g * g + square)
    return (g * sin(w) / w) ** 2


def inverse(p):
    lo, hi = 0.0, 0.25
    if p > hop(lo) + 1e-12 or p < hop(hi) - 1e-12:
        raise ValueError("Outside the calibrated range")
    for _ in range(60):
        mid = (lo + hi) / 2
        if hop(mid) > p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def bounds(b, eps):
    near, far = sorted(b["mirrors"].values(), key=lambda m: m["first"])
    f, n = far["outgoing"], near["outgoing"]
    lower, upper = (f - eps) / (n + eps), (f + eps) / (n - eps)
    if lower > hop(0) + 1e-12 or upper < hop(0.25) - 1e-12:
        raise ValueError("No compatible calibration")
    return inverse(min(upper, hop(0))), inverse(max(lower, hop(0.25)))


def infer(controls, epsilon=0.0):
    """Read the middle link without a local electric measurement."""
    base, forward, backward = [bounds(r, epsilon) for r in controls]
    delta = forward[0] - backward[1], forward[1] - backward[0]
    cases = [4 * sign / (8 * reference) for sign in delta for reference in base]
    return min(cases), max(cases)


def predict(controls):
    lo, hi = infer(controls)
    e = (lo + hi) / 2
    # Reference contrast four to contrast one divides squared detuning by 256.
    blank = inverse(ratio(controls[0])) / 256
    return {
        "electric": e,
        "interval": infer(controls, 1e-6),
        "price": e**2 / 18,
        "target": [hop(blank * (1 + 2 * s * e) ** 2) for s in (1, -1)],
    }


def report():
    routes = registration()
    trials = {name: {} for name in routes}
    transfers = {}
    for field in FIELDS:

        def run(which, j, start, e=field):
            return bank(routes[which]["order"], start, j, e)

        controls = [run("via_A1", 4, 0, 0), run("via_A1", 4, 0), run("via_A1", 4, 3)]
        proposal = predict(controls)
        held = [ratio(run("via_A2", 1, x)) for x in (0, 3)]
        transfers[str(field)] = {**proposal, "read": held}
        for name in routes:
            trials[name][str(field)] = {
                str(j): {side: run(name, j, x) for side, x in (("C", 0), ("T", 3))}
                for j in (1, 4)
            }
    return {
        "manifest": PIN,
        "plan": PLAN,
        "registration": routes,
        "transfer": transfers,
        "trials": trials,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))

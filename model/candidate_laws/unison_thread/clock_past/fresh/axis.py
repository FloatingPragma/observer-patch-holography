"""Follow-up. Fit a separate origin for each actual receiver of the fresh data."""

import json
import sys

import numpy as np
from scipy.optimize import minimize

from . import read
from .. import centre, certify, extend


def packet(home):
    info, data = read.load()
    size = len(data["sign"])
    root = json.loads((read.HERE / "panel.json").read_bytes())
    clock = [(t, home) for t in range(1, size + 1)]
    points = {
        k: list(map(tuple, p["anchors"] + list(p["queries"].values())))
        for k, p in [("five", root["five"]), ("six", root)]
    }
    raw = certify.mates(data["labels"], data["words"], data["sign"])
    graph = certify.successors(raw, sorted(set(clock + points["five"] + points["six"])))
    return info, clock, graph, points


def constraints(clock, graph, tests):
    rest = [p for p in tests if p not in clock]
    rel = np.zeros((len(rest), len(rest)), bool)
    for i, e in enumerate(rest):
        rel[i, certify.future(graph, e, rest)] = True
    bounds = np.array([certify.boundaries(graph, e, clock) for e in rest])
    return rest, rel, bounds


def fit(info, clock, home, rest, rel, pf, verbose=False):
    rng = np.random.default_rng(166411)
    p, f = pf.T
    size = len(clock)
    for i in range(4):
        if i < 3:
            x = extend.init(info, rest, pf, rng, [0.3, 1, 0.05][i], home)
        else:
            x = rng.normal(size=(len(rel), 4))
            x[:, 0] = (p + f) / 2
            x[:, 1:] *= ((f - p - 1) / (2 * np.linalg.norm(x[:, 1:], axis=1)))[:, None]
        for margin in (0.05, 0.003, 0.0001):
            fn = centre.energy(rel, pf, margin, size=size)
            r = minimize(
                fn,
                x.ravel(),
                method="L-BFGS-B",
                jac=True,
                options=dict(maxcor=25, maxiter=1900, ftol=1e-15),
            )
            x = r.x.reshape(-1, 4)
            if verbose:
                print(
                    home,
                    len(rest),
                    i,
                    margin,
                    r.fun,
                    r.nit,
                    file=sys.stderr,
                    flush=True,
                )
            if r.fun < 0.05 * margin**2:
                coords = np.rint(x * centre.GRID).astype(int).tolist()
                gap = centre.validate(coords, rel, pf, size)
                return dict(start=i, margin=margin, coordinates=coords, gap=gap)
    return None


def report(home, verbose=False):
    info, clock, graph, panels = packet(home)
    out = {}
    for key, tests in panels.items():
        rest, rel, pf = constraints(clock, graph, tests)
        fit_result = fit(info, clock, home, rest, rel, pf, verbose)
        if fit_result is not None:
            all_coords = fit_result["coordinates"] + [
                [centre.GRID * t, 0, 0, 0] for t, h in clock
            ]
            fit_result["verified"] = certify.verify_pairs(
                rest + clock, all_coords, graph
            )
        out[key] = dict(events=rest, bounds=pf.tolist(), fit=fit_result)
    return dict(home=home, central=len(clock), grid=centre.GRID, **out)


if __name__ == "__main__":
    print(json.dumps(report(int(sys.argv[1]), True), indent=1))

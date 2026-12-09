"""A separate arm compares a short booked exchange sequence on three tagged native pairs."""

import argparse
import cmath
import json
import math
from pathlib import Path

import numpy as np

from measure import LOAD, MASKS, coherent_operator, fetch, panel, prepare, swap_term

HERE = Path(__file__).resolve().parent
ANGLE = 2**-16
COPIES = 2**50


def evolve(stations, edges, stocks, sign):
    sites = sorted(stocks)
    bonds = sorted(edges)
    i = {u: n for n, u in enumerate(sites)}

    def component(mask):
        labs, fs, _ = prepare(stations, edges, stocks, mask)
        return tuple(labs[u] for u in sites) + tuple(fs[e] for e in bonds)

    a, b = component((0, 0, 0)), component((0, 1, 0))
    root = 1 / math.sqrt(2)
    psi = {a: root, b: sign * root}
    z = cmath.exp(-1j * ANGLE)
    phases = [cmath.exp(-8j * j * j * ANGLE) for j in range(3)]
    for j, (u, v) in enumerate(bonds):
        x, y, k = i[u], i[v], len(sites) + j
        future = {}
        for key, w in psi.items():
            left, right, flux = key[x], key[y], key[k]
            term = swap_term(left, right, flux)
            new = list(key)
            new[x], new[y], new[k] = term.left, term.right, term.flux
            new = tuple(new)
            v0 = phases[abs(LOAD[left] - LOAD[right])] * w
            future[key] = future.get(key, 0) + (1 + z) * v0 / 2
            future[new] = future.get(new, 0) + (1 - z) * v0 / 2
        psi = future
    assert abs(sum(abs(v) ** 2 for v in psi.values()) - 1) < 1e-12
    return root * (psi.get(a, 0) + sign * psi.get(b, 0))


def acquire():
    result = []
    for radius in (2582, 3000, 7904):
        stations, edges, stocks, release = fetch(radius)
        panels = {m: panel(stations, edges, stocks, m) for m in MASKS}
        predicted = coherent_operator(stations, edges, stocks, panels)
        rng = np.random.default_rng(202612088622 + radius)
        clicks = {}
        imag = {}
        for name, sign in [("even", 1), ("odd", -1)]:
            a = evolve(stations, edges, stocks, sign)
            imag[name] = a.imag
            clicks[name] = int(rng.binomial(COPIES, (1 - a.imag) / 2))
        delta = 2 * (clicks["odd"] - clicks["even"]) / (COPIES * ANGLE)
        # Local h has norm at most 8*(2-0)^2+1. By Leibniz the third
        # derivative of the ordered product has norm at most (sum ||h||)^3.
        # Both source vectors and native local operators are real in this basis;
        # the imaginary constant and the imaginary quadratic Taylor term vanish.
        truncation = (33 * len(edges)) ** 3 * ANGLE**2 / 3
        shot_error = 2 * math.sqrt(math.log(2 * 3 / 0.01) / COPIES) / ANGLE
        ideal = (imag["even"] - imag["odd"]) / ANGLE
        assert abs(ideal - 1) <= truncation and abs(delta - ideal) <= shot_error
        error = shot_error + truncation
        assert delta - error > 0 and delta - error <= 1 <= delta + error
        result.append(
            dict(
                run=release["run"],
                manifest_sha256=release["manifest_sha256"],
                predicted_contact_difference=predicted["phase_odd_minus_even_contact"],
                bookings=len(edges),
                phase_dial_radians=ANGLE,
                shots_per_arm=COPIES,
                quadrature_clicks=clicks,
                ideal_finite_phase_slope=ideal,
                finite_slope_bias_bound=truncation,
                simultaneous_count_error=shot_error,
                reading=delta,
                interval=[delta - error, delta + error],
            )
        )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = acquire()
    path = HERE / "phases.json"
    if args.verify:
        assert result == json.loads(path.read_bytes())
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")
    print([(r["run"], r["reading"], r["interval"]) for r in result])

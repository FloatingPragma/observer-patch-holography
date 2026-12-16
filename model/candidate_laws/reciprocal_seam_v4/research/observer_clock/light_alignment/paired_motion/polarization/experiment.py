"""Compare the activation price against relative motion and a second booking."""

import argparse
import json

import numpy as np
from scipy.fft import dct
from scipy.linalg import eigvalsh

from .. import survey
from . import angular, loop, meter, motion, supply, transport


def response(q, ports, gap, nodes=motion.NODES):
    """Three positions modulate the uniform charge on both copies of the chart."""
    f = ports.positions-ports.positions.mean(axis=0)
    x = np.tile(f, (2, 1))
    v = np.vstack((x, np.zeros_like(x))).astype(complex)/np.sqrt(len(x))
    adj = q.conj().T.tocsr()
    y = adj @ v
    neutral = (y.conj().T @ y).real
    root = ports.limit*np.cos(np.pi*(np.arange(nodes)+.5)/(2*nodes))
    coeff = dct(np.hypot(gap, root)-gap, type=2)/nodes
    prev = v
    curr = (2/ports.limit**2)*(q @ y)-prev
    out = coeff[0]*prev/2+coeff[1]*curr
    for a in coeff[2:]:
        prev, curr = curr, (4/ports.limit**2)*(q @ (adj @ curr))-2*curr-prev
        out += a*curr
    first = (v.conj().T @ out).real
    second = (out.conj().T @ out).real
    return dict(first=first, second=second, neutral=neutral,
                rates=eigvalsh(2*gap*first, neutral),
                inferred=eigvalsh(neutral-second, 2*first))


def check(results):
    """Reject unresolved readings, including in the full-size release."""
    homes = list(results["homes"].values())
    for row in homes:
        if row["connected"] != 1:
            raise ValueError("Check sign ordering on the occupied modes")
        for sample in row["store"].values():
            for name, price in sample["prices"].items():
                lo, hi = sample["returns"][name]["interval"]
                if not lo < price < hi:
                    raise ValueError("Price missed by the storage clock")
        for record in row["store"]["balanced"]["battery"].values():
            if record["reverse_error"] > 1e-12 or abs(record["switch"]) > 1e-12:
                raise ValueError("Supply did not close on the selected line")
        spin = row["spin"]
        if min(spin["order"]) < 1-1e-12 or spin["sign"] != -1:
            raise ValueError("Check turns and occupied exchange")
        np.testing.assert_allclose(spin["full"], np.tile([1., 0.], (6, 1)), atol=1e-12, rtol=0)
        np.testing.assert_allclose(spin["selection"], [[.25, 0., .75], [.125, .125, .75]],
                                   atol=1e-12, rtol=0)
        np.testing.assert_allclose(spin["bypass"], [0., .25, .75], atol=1e-12, rtol=0)
        if np.max(abs(np.asarray(spin["counts"])/motion.COPIES-spin["selection"])) > motion.pad():
            raise ValueError("The charged crossing missed its band")
    for home, key, read in [(x, "balanced", x["free"]) for x in homes]+[
            (homes[0], "clamped", results["prior"])]:
        lo, hi = read["motion"]["interval"]
        if not lo < home["store"][key]["half"] < hi:
            raise ValueError("Motion and symmetric price disagree")
        if max(read["held"]["error"]) > read["held"]["width"]:
            raise ValueError("Held delivery missed")
    if "response" in results:
        gap = homes[0]["store"]["balanced"]["half"]
        local = results["local"]
        if not (local["mixed"] > 0 and local["relaxed"][2] < gap < local["shared_tags"][2]):
            raise ValueError("Check the relaxation control against the uniform price")
        np.testing.assert_allclose(results["response"]["inferred"], gap, atol=1e-9, rtol=0)
        if max(results["response"]["rates"]) >= .25:
            raise ValueError("Check the immediate recoil comparison")
        held = homes[0]["free"]["held"]
        if abs(held["predicted"][1]-results["scalar"][1]) <= held["width"]:
            raise ValueError("The scalar alternative is unresolved")


def run(audit=False):
    data = survey.recover()
    choice = loop.selection()
    base = choice["bias"]
    constrained, shifted = (-3, 0), (-2, 1)
    results = dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                   contacts=survey.screen_patch.PIN, copies=motion.COPIES, risk=motion.RISK,
                   isolated=meter.native(), loop=choice,
                   clamped=[supply.controls(b, False) for b in (constrained, shifted)],
                   homes={})
    for i, home in enumerate(data.homes):
        rng = np.random.default_rng([2026120202, home])
        ports = transport.build(data, optical=i == 0)
        q = ports.operator()
        sources = {key: meter.compare(bias, rng, cell) for key, bias, cell in (
            ("balanced", base, -2), ("clamped", constrained, -3), ("offset", shifted, -3))}
        gap = sources["balanced"]["half"]
        line = motion.trial(ports, q, gap, rng)
        results["homes"][home] = dict(chart=ports.census(), connected=loop.components(q),
                                      store=sources, free=line, spin=angular.experiment(ports, rng))
        if i == 0:
            initial = ports
            results["boundary"] = transport.boundary(ports)
            # Changing both rail prices by the same amount leaves all these rates intact.
            fixed = sources["clamped"]["half"]
            if abs(fixed-sources["offset"]["half"]) > 1e-14:
                raise ValueError("Check offset comparison")
            results["prior"] = motion.trial(ports, q, fixed, rng)
            if audit:
                results["response"] = response(q, ports, gap)
                results["local"] = loop.exhaustive(loop.three().operator())
                # A changed release keeps the alphabet, edges and all spatial symmetries.
                scalar = ports.operator(coherent=False)
                _, altered = motion.interpolate(scalar, ports.packet(1631), ports.limit, [],
                                                gap, motion.HELD)
                at, = np.flatnonzero(data.reports == 1631)
                results["scalar"] = motion.indicators(altered, len(data.reports), at)
        else:
            for a in ("directions", "weights", "targets", "positions"):
                np.testing.assert_array_equal(getattr(initial, a), getattr(ports, a))
    check(results)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true", help="compare impulse and alternative laws")
    args = parser.parse_args()
    print(json.dumps(run(args.audit), allow_nan=False, default=lambda x: np.asarray(x).tolist()))

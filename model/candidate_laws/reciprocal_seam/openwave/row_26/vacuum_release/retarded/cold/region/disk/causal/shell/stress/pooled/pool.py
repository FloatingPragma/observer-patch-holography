"""Survey-only lower functionals. Arb verifies the proposed interval endpoints."""

import argparse
import json
from math import exp
from pathlib import Path

from ... import read as base

HERE = Path(__file__).parent
s = base.s
arb = base.arb


def weight(r, beta):
    return 2 * (r ** (2 + beta) - 1) / ((2 + beta) * (r * r - 1)) - 1


def radial(x, r, beta):
    """Density in log radius of the paired-shell average."""
    return (
        2
        * beta
        * (r ** (2 + beta) * exp(-beta * x) - exp(2 * x))
        / ((r * r - 1) * (2 + beta) * weight(r, beta))
    )


def bounds(sector, kernels):
    a, b = s.nominal(8), s.nominal(16)
    A = base.modes(8, sector, kernels)
    B = base.modes(16, sector, kernels)
    W = base.work(sector, kernels[2])
    weights = {str(g): weight(b / a, 1 - arb(1) / (g * g)) for g in (2, 3, 4, 5)}
    records = []
    for q, p in base.launches(sector):

        def push(pair):
            e, h = pair
            return q.transpose() * e * q + p.transpose() * h * p

        inner = push(A) / a
        pair = (push(B) * b - push(A) * a) / (b * b - a * a)
        report = {}
        for name, value in (
            ("inner", inner),
            ("deficit", pair - inner),
            *((key, inner - (pair - inner) / value) for key, value in weights.items()),
        ):
            trial = s.record(value, W)
            if name in {"2", "3"} and sector == (0, 1) and len(records) == 2:
                # The interval extending below zero alone would not prove failure.
                seed = base.arb_mat([[x] for x in trial["ends"][0]["stream"]])
                assert (seed.transpose() * value * seed)[0, 0] < 0
            report[name] = [trial["lower"], trial["upper"]]
        records.append(report)
    return records


def run():
    result = {}
    with base.ctx.workdps(165):
        for period in (192, 384):
            kernels = s.d.kernels(period, 16, price=True)
            result[str(period)] = {
                f"{ell},{p}": bounds((ell, p), kernels)
                for ell, p in s.SPLIT
                if p == 1 or ell in (0, 3)
            }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = run()
    if parser.parse_args().verify:
        assert data == json.loads((HERE / "readings.json").read_text())
        print("Verified the inner and annular functionals.")
    else:
        print(json.dumps(data, indent=2))

"""Price each colour, compare a single lag to a uniform finite source window."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from .. import response as r
from ..light import read as light

HERE = Path(__file__).resolve().parent
T = 352


def work(tickets, red):
    # Absolute work in comparison units on a fresh c5 blank.
    price = 0.0
    for j in tickets:
        for slot in range(3):
            colour = -1 if red and slot == 0 else 1
            _, dy = r.m.exits(0.273, j, colour)
            price += (4 * j) ** 2 * np.vdot(dy, dy).real
    return price * (r.H * 24 / (2 * r.K)) / (3 * len(tickets))


def sine_score(sites, psi):
    # Twice sin(pi*k/6) in Z[sqrt(3)]. Recover the exact integer packet.
    ints = (36 - (sites[:, 0] ** 2 + sites[:, 0] * sites[:, 1] + sites[:, 1] ** 2)) ** 2
    norm = int(ints @ ints)
    np.testing.assert_allclose(ints / np.sqrt(norm), psi)
    where = {tuple(x): i for i, x in enumerate(sites)}
    table = np.array([(0, 0), (1, 0), (0, 1), (2, 0), (0, 1), (1, 0)])
    table = np.vstack([table, -table])
    a = 2 * sites[:, 0] + sites[:, 1]
    coeff = np.zeros(2, dtype=np.int64)
    for i, x in enumerate(sites):
        for e in r.m.a.gate.SIDES:
            j = where.get(tuple(x + e))
            if j is not None:
                coeff += (
                    ints[i]
                    * ints[j]
                    * (a[j] - a[i])
                    * (table[a[i] % 12] - table[a[j] % 12])
                )
    return [str(Fraction(int(t), 4 * norm)) for t in coeff]


def run():
    records = {}
    for name in ("inverse", "same_draw_law"):
        tickets = light.CASES[name][0]
        red, blue = work(tickets, True), work(tickets, False)
        s = np.mean([(4 * j) ** 2 for j in tickets])
        limit = light.constants(tickets, tickets)
        np.testing.assert_allclose(red - blue, limit["work"], rtol=1e-12)
        records[name] = dict(
            red=red,
            blue=blue,
            weak_work_red=T * red,
            weak_work_blue=T * blue,
            floor_per_booking=s / 144,
            weak_impulse=limit["impulse"],
        )
    sites, p, score = r.observer()
    x = (sites @ r.m.a.gate.BASIS)[:, 0]
    k = np.pi / 6
    z = np.cos(k / 2)
    lam = 8 - 4 * z * (z + 1)
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    t = np.sqrt(4 * (2 + z) * (7 + z + z * z) / ((1 + z) * (1 + 2 * z) ** 2))
    J = score[:, 0] @ np.exp(-2j * k * x)
    span = int(np.ceil(np.pi / theta))
    radii = np.array([32, 64, 128, 192])
    lags = np.floor(t * radii).astype(int)[:, None] + np.arange(span)
    g = r.tape(sites + radii[:, None, None] * [1, 0], r.FLOWER, int(4 * radii.max()))
    slopes = light.measure(g, (-1,), (-1,))[0]
    impulse = (slopes @ score[:, 0]) * r.H**2 / len(sites)
    rows = []
    for i, (R, ages) in enumerate(zip(radii, lags, strict=True)):
        target = np.real(J * np.exp(2j * (ages * theta - R * k)))
        hits = impulse[ages, i] * R**2
        rows.append(
            dict(
                radius=int(R),
                first=int(ages[0]),
                through=int(ages[-1]),
                inward_index=int(target.argmax()),
                outward_index=int(target.argmin()),
                all_scaled=hits.tolist(),
                uniform_4R_scaled=R * R * impulse[: 4 * R + 1, i].sum() / (4 * R),
            )
        )
    return dict(
        records=records,
        window=T,
        phase=theta,
        lag_ratio=t,
        score=J.imag,
        exact_score=sine_score(sites, p),
        rows=rows,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run()
    if args.verify:
        saved = json.loads((HERE / "readings.json").read_text())
        assert result.pop("exact_score") == saved.pop("exact_score")
        r.check(result, saved)
        print("Verified release windows and absolute work.")
    else:
        print(json.dumps(result, allow_nan=False, indent=2))

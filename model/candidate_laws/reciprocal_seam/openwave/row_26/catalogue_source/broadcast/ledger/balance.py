"""Field-work balance of the assisted two-order read, including both exits."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path

from scipy.special import j0, j1
from .. import read, stock

HERE = Path(__file__).resolve().parent
K = read.K


def stationary(energy, omega, one_lap, common, visibility):
    """All prices are in the projected field calibration Q/(2 kappa)."""
    # Displaced c5 ground averaged over a free phase. The excess input
    # has a Poisson number law, with mean energy / omega.
    z = 4 * sqrt(one_lap * energy) / omega
    contrast = visibility * j0(z)
    weighted = -omega * visibility * z * j1(z) / 2
    rows = []
    for name, sign in [("home", 1), ("arrived", -1)]:
        p = (1 + sign * contrast) / 2
        incoming = energy + sign * weighted / (2 * p)
        assert incoming >= -1e-14
        outgoing = incoming + one_lap / p
        pulse = common if sign < 0 else 0.0
        rows.append(
            dict(
                order=name,
                probability=p,
                conditional_input=incoming,
                retained_odd=outgoing,
                assisted_pulse=pulse,
                field_gain=outgoing - incoming + pulse,
            )
        )

    def average(name):
        return sum(row["probability"] * row[name] for row in rows)

    assert abs(average("conditional_input") - energy) < 1e-13
    assert abs(average("retained_odd") - energy - 2 * one_lap) < 1e-13
    return dict(
        input=energy,
        branches=rows,
        retained_odd=average("retained_odd"),
        common=average("assisted_pulse"),
        field_gain=average("field_gain"),
        field_after=average("retained_odd") + average("assisted_pulse"),
    )


def region(patch, pair, pulse, beta, share):
    """One positive allocation of the pulse work to seam and face records."""
    assert patch["complete"] and F(1, 18) < share <= F(1, 6)
    support = {t[k] for t in pair[8] for k in (0, 3)}
    edges = list(zip(patch["left"], patch["right"], strict=True))
    corners = patch["corners"]
    b = [F(0)] * (len(corners) + 1)
    degree = [0] * len(b)
    for (i, j), x in zip(edges, pulse, strict=True):
        assert i >= 0 and (j >= 0 or not x)
        b[i] -= F(2 * x, corners[i])
        if j >= 0:
            b[j] += F(2 * x, corners[j])
        degree[i] += 1
        degree[j] += 1
    parts = {"internal": F(0), "boundary": F(0), "disjoint": F(0), "other_faces": F(0)}
    for (i, j), x, tap in zip(edges, beta, patch["taps"], strict=True):
        assert j >= 0 or (not b[i] and not x)
        count = int(tap[0] in support) + int(tap[3] in support)
        label = ["disjoint", "boundary", "internal"][count]
        price = x**2 - x * (b[i] - b[j]) / 3 + share * (b[i] ** 2 + b[j] ** 2)
        assert price >= 0
        parts[label] += price / (2 * K)
    for i, k in enumerate(corners):
        assert degree[i] <= k
        rest = (F(k, 6) - degree[i] * share) * b[i] ** 2
        parts["internal" if i < 2 else "other_faces"] += rest / (2 * K)
    assert sum(parts.values()) == F(sum(x * x for x in pulse), 2 * K)
    return parts


def audit(case, pair, patch):
    assert case["face"] == pair[:2]
    lam, x = pair[2], pair[6]
    assert pair[4:6] == [6, 6] and x == -3
    length = 2 * lam
    energy = F(case["energy"])
    assert energy == F(x * x, 2 * K * length)
    omega = sqrt(lam * (1 - lam / 36))
    odd = read.m.drive(patch, pair, internal=True)["drive"]
    even = read.m.drive(patch, pair, internal=True, common=True)["drive"]
    assert sum(x * y for x, y in zip(odd, even, strict=True)) == 0
    lap = F(sum(y * y for y in odd), 2 * K)
    common = F(sum(y * y for y in even), 2 * K)
    assert lap == F(9 * length, 2 * K) and common == F(case["work"])
    vis = exp(-2 * float(lap) / omega)
    assert abs(vis - case["visibility"]) < 1e-14
    occupied, blank = [
        stationary(e, omega, float(lap), float(common), vis)
        for e in (float(energy), 0.0)
    ]
    change = occupied["field_gain"] - blank["field_gain"]
    assert abs(change - case["assisted"]["excess_work"]) < 1e-13
    assert (
        abs(occupied["field_after"] - blank["field_after"] - change - float(energy))
        < 1e-13
    )
    # Exact work in the exterior half-step electric squares. Include
    # only the disjoint, two-face-complete seams identified in the receipt.
    beta = read.step(patch, even)
    rows = case["exterior_rows"]
    assert all(beta[i] == F(y) and not even[i] for i, y in rows)
    seen = sum(beta[i] ** 2 for i, _ in rows) / (8 * K)
    assert 0 < seen < common
    shares = {}
    for share in (F(1, 6), F(1, 12)):
        parts = region(patch, pair, even, beta, share)
        assert parts["disjoint"] > seen
        assert region(patch, pair, odd, read.step(patch, odd), share)["internal"] == lap
        shares[str(share)] = dict(
            per_pulse={k: str(v) for k, v in parts.items()},
            local_occupied_minus_blank=float(energy)
            + float(parts["internal"]) * case["assisted"]["extra_probability"],
        )
    assert len({s["per_pulse"]["internal"] for s in shares.values()}) == 2
    # Ground input. In the odd oscillator, for n>0 each exit leaves
    # a quarter of the Poisson mass of the doubled displacement.
    mu = 4 * float(lap) / omega
    budget_lines = 8
    term = exp(-mu)
    total = term
    for n in range(1, budget_lines + 1):
        term *= mu / n
        total += term
    return dict(
        face=case["face"],
        formed=case["formed"],
        helper=case["assisted"]["helper"],
        omega=omega,
        one_lap=str(lap),
        common_pulse=str(common),
        occupied=occupied,
        blank=blank,
        occupied_minus_blank=dict(
            confined=float(energy),
            controller_to_field=change,
            residual_after_return=occupied["field_after"] - blank["field_after"],
            resolved_electric_after_one=float(seen)
            * case["assisted"]["extra_probability"],
        ),
        outside_seams_with_response=len(rows),
        exterior_electric_per_pulse=str(seen),
        positive_allocations_after_one=shares,
        no_helper_gain=float(2 * lap + common),
        no_common_loop_gain=float(2 * lap),
        fixed_phase_odd_gain=[
            float(2 * lap) - 3 * sign * x * vis / K for sign in (1, -1)
        ],
        blank_odd_tail=dict(
            lines=budget_lines,
            threshold=budget_lines * omega,
            probability=(1 - total) / 2,
        ),
    )


def run(mounted=False):
    helper = stock.verify(mounted)
    raw = (read.HERE / "readings.json").read_bytes()
    data = json.loads(raw)
    assert data["manifest_sha256"] == read.m.PIN
    assert (
        data["source"]
        == sha256((read.m.HERE / "readings.json").read_bytes()).hexdigest()
    )
    pairs, patches, _ = read.m.source_data()
    out = []
    for case in data["cases"]:
        (i,) = [j for j, pair in enumerate(pairs) if pair[:2] == case["face"]]
        address, code = helper[tuple(case["face"])]
        assert (address, code) == (
            case["assisted"]["helper"],
            case["assisted"]["stock"],
        )
        out.append(audit(case, pairs[i], patches[i]))
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        broadcast_sha256=sha256(raw).hexdigest(),
        stock_sha256=sha256((read.HERE / "stock.json").read_bytes()).hexdigest(),
        cases=out,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run(args.archive)
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    assert read.m.matches(path, result)
    print("Verified retained odd energy, common pulses and net field gain.")

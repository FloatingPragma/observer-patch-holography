"""Closed triangular supports on the delivered Relay chart, in radar time units."""

import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from ...unison_reply import front, packet, records
from ..echo import clock
from . import far_runs
from .ratio import bounds

HERE = Path(__file__).parent
EXCHANGE = HERE.parent / "exchange"
CHART = EXCHANGE / "chart.json"
OPTICAL = HERE.parent / "radar" / "optical.json"
BOOK = EXCHANGE / "bearing_receipts.json"
DATA = EXCHANGE / "bearing.npz"
LAUNCHES = ((0, 10, 0, 3), (10, 0, 16, 3), (0, 7, 0, 1), (7, 0, 10, 1))


def onsets(response, expected=3):
    """Count from write one's close, with the two threshold controls."""
    observed = []
    for tol in (1e-10, 1e-8, 1e-6):
        hit = np.flatnonzero(abs(response) > tol)
        if not hit.size:
            raise ValueError("no onset")
        observed.append(int(hit[0]))
    if observed != [expected]*3:
        raise ValueError("different return bin")
    return observed[1]


def read():
    """Recheck six bearing deliveries and match every far route to the chart."""
    chart = json.loads(CHART.read_bytes())
    optical = json.loads(OPTICAL.read_bytes())
    book = json.loads(BOOK.read_bytes())
    receipt, archive = packet.digest(BOOK), packet.digest(DATA)
    if not (
        receipt == chart["receipt"] == optical["archive"]["receipt"]
        and archive == book["file"] == optical["archive"]["records"]
        and chart["dimension"] == 3
    ):
        raise ValueError("chart provenance")
    rows, seams, faces = [], {}, None
    with np.load(DATA, allow_pickle=False) as data:
        for src, dst, first, expected in LAUNCHES:
            pair = []
            for j, sign in enumerate((-1, 1)):
                key = f"sweep-{first+j}"
                i, t, h = packet.unpack(data, key)
                records.verify(i, t, h)
                root = clock.commitment(i, t, h)
                seals = book["cases"][key]["seals"]
                if len(seals) != 20 or any(
                    seal["receiver"] != k or seal["active_sha256"] != root or
                    seal["last_repair"] != len(h) or seal["last_receipt"] + 1 != seal["seal"]
                    for k, seal in enumerate(seals)
                ):
                    raise ValueError("bearing seal")
                if faces is None:
                    faces = i["faces"]
                if faces != i["faces"] or len(h) <= 25 or i["stop_flags"][-1] != 0:
                    raise ValueError("bearing settlement")
                mesh = front.field.layout(i)
                gain = front._gains(mesh, front._words(i)[:25], t["lab"][:25])
                want = np.zeros_like(gain)
                want[0, src] = sign
                np.testing.assert_array_equal(gain, want)
                a, b = mesh.pair[src]
                seams[src] = sorted(set(faces[a]) & set(faces[b]))
                pair.append((i, t))
            (i, neg), (k, pos) = pair
            np.testing.assert_array_equal(i["ballots"], k["ballots"])
            for field in ("lo", "hi", "lab"):
                np.testing.assert_array_equal(neg[field][0], pos[field][0])
            shift = (pos["close"][:25, dst] - neg["close"][:25, dst])/2
            lag = onsets(shift, expected)
            rows.append(dict(source=src, target=dst, pair=[first, first+1],
                             lag=lag, half_difference=shift[:lag+1].tolist()))
    counts = [0, 0]
    for case, (key, (i, t, h)) in zip(far_runs.cases(), far_runs.load(), strict=True):
        name, total, route, q, _, _ = case
        if key != name or faces != i["faces"]:
            raise ValueError("changed face assignment")
        far_runs.validate(i, t, h, total, route, q)
        counts[route] += 1
    if counts != [144, 144]:
        raise ValueError("missing matched route")
    source = dict(
        chart=packet.digest(CHART), optical=packet.digest(OPTICAL),
        bearing_receipt=receipt, bearing_archive=archive,
        route_receipt=packet.digest(far_runs.BOOK), route_counts=counts,
        launches=rows,
    )
    return source, faces, seams, np.asarray(chart["gram"])


def check(gram, faces, seams):
    """Verify all local Gram blocks for the analytic certificate, entry by entry."""
    if (gram.shape != (12, 12) or not np.isfinite(gram).all()
            or faces[11] != [3, 4, 2] or faces[8] != [10, 7, 6]
            or seams != {0: [0, 1], 10: [2, 4], 7: [1, 8]}):
        raise ValueError("different chart addresses")
    c = 1/arb(5).sqrt()
    max_error = arb(0)

    def block(left, right, target):
        nonlocal max_error
        for i, row in zip(left, target, strict=True):
            for j, y in zip(right, row, strict=True):
                for value in (gram[i, j], gram[j, i]):
                    error = abs(arb(float(value)) - y)
                    if not error < arb("1e-12"):
                        raise ValueError("nonround comparison")
                    max_error = max_error.max(error)

    for items in (faces[11], faces[8], *seams.values()):
        block(items, items, [[1 if i == j else c for j in items] for i in items])
    block(faces[11], faces[8], [[-c, -c, c], [-c, -1, -c], [c, -c, c]])
    block(seams[0], seams[10], [[-c, -c], [-1, -c]])
    block(seams[0], seams[7], [[c, -c], [1, c]])
    return bounds(max_error*10**15)


def implication(theta, beta, gamma=None):
    """Endpoints of strict bounds, under the hypotheses in PATCH.md."""
    d = 2*theta/beta if gamma is None else theta/(beta-gamma)
    duration = (36 - 4*d**2).sqrt()
    return dict(
        separation_degrees=bounds(theta*180/arb.pi()),
        calibration_degrees=bounds(beta*180/arb.pi()),
        second_calibration_degrees=None if gamma is None else bounds(gamma*180/arb.pi()),
        distance_floor=bounds(d),
        duration_ceiling_unit_lapse=bounds(duration),
        loss_floor_unit_lapse=bounds(6-duration),
        lapse_floor_for_six=bounds(6/duration),
    )


def geometry():
    c = 1/arb(5).sqrt()
    maximum = c*(2/(1+c)).sqrt()
    theta = maximum.acos()
    beta = 4*arb.pi()/5
    # Allow any actual Gram matrix within the declared entry tolerance.
    h = (1+2*c)/3
    e = arb("1e-12")/h
    smaller = ((maximum+e)/(1-e)).acos()
    larger = ((beta.cos()-e)/(1-e)).acos()
    return dict(
        max_cosine=bounds(maximum),
        chord_per_radius=bounds((2-2*maximum).sqrt()),
        round=implication(theta, beta),
        gram_tolerance_1e_12=implication(smaller, larger),
        common_delay=implication(theta, beta, arb.pi()/3),
        unrestricted_radar_locations=implication(theta, arb.pi()),
        centre_control=implication((-arb(1)/3).acos(), beta),
    )


def report():
    source, faces, seams, gram = read()
    with ctx.workprec(128):
        error = check(gram, faces, seams)
        return dict(
            **source, corners=[faces[11], faces[8]],
            seam_corners={str(k): v for k, v in seams.items()},
            max_error_times_1e15=error, **geometry(),
        )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=1))

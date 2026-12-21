"""Which way does measured work pass when the sign moves forward?"""

from collections import Counter
import json
from math import exp
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..geometry import ball
from ..quantum.instrument import event
from ..receipts import same
from . import pair_energy, stop_energy

RECEIPT = Path(__file__).with_suffix(".json")
CUTS = ((6, 15, 10), (15, 10), (10,))
PAYEES = {10: 14, 15: 5, 6: 16}


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=0)


def plan(sim, sign, extra):
    for a, b in ((0, 6), (6, 15)):
        yield stop_energy.move(sim, a, b, sign), (0, 0, 2, 4), "odd"
        if a == 0:
            for _ in range(extra):
                yield event(sim, (0, 6), int(sign < 0)), (1, 0), "waiting"
    yield event(sim, (10, 15), 0), (0, 0, 1, 2, 1, 4), "strict"
    # Each pair shares a participant with the next one.
    for donor, n in [(10, 4), (15, 2), (6, 5)]:
        payee = PAYEES[donor]
        pair = tuple(sorted((donor, payee)))
        for _ in range(n):
            yield event(sim, pair, int(donor > payee), "reserve"), (0, 0), "payout"
        if donor != 6:
            peer = 15 if donor == 10 else 6
            yield (
                event(sim, tuple(sorted((donor, peer))), int(donor > peer), "reserve"),
                (0, 0),
                "empty_reserve",
            )


def incoming(record, sender):
    """Current before a moving contact, including the sign and the opposite flow."""
    a, b = record["before"]["load"]
    x, y = record["before"]["reserve2"]
    return (1 if sender == 0 else -1) * ((x - y) / 2 + (a - 1) ** 2 - (b - 1) ** 2)


def compare(graph, sign, start2, extra, unit, edge):
    sim = stop_energy.opening(graph, sign, 0)
    sim.reserve2[[0, 15]] = [start2, 19 - start2]
    sim.energy2 = sim.total()
    sim.check()
    original = sim.reserve2.copy()
    assert sim.energy2 == 132
    steps = list(plan(sim, sign, extra))
    exposure = 1.0
    approval = 1.0
    ticks = Counter()
    paid = Counter()
    collectors = {}
    crossings = []
    fields = Counter()
    moves = []
    for i, (op, key, kind) in enumerate(steps):
        actors = sim.actors(op)
        if i:
            assert set(actors) & set(sim.actors(steps[i - 1][0]))
        pending = {h for later, _, _ in steps[i:] for h in sim.actors(later)}
        exposure *= stop_energy.address(sim, op, pending)
        row, reports, prob = stop_energy.read_branch(sim, op, key)
        ticks.update(h for h, bit in zip(actors, key[:2], strict=True) if bit == 0)
        if kind != "payout":
            assert row["outcome"] == kind
        if kind in ("odd", "strict"):
            sender = actors.index((0, 6, 15)[len(crossings)])
            e, f = (row[when]["electric"][0] for when in ("before", "after"))
            assert e == 0 and abs(f) == 1
            crossings.append(incoming(row, sender))
            moves.append(
                [list(actors), row["before"]["reserve2"], row["before"]["load"]]
            )
            for home in actors:
                fields[home] += f * f - e * e  # half-units per home
        if kind == "strict":
            assert reports[2]["home"] == reports[4]["home"] == 10
            detected = reports[2]["probabilities"]
            # Before selecting work or phase answers for cashing out.
            before_tags = (
                exposure
                * approval
                * reports[0]["probabilities"][0]
                * reports[1]["probabilities"][0]
            )
            receipt_ticks = [ticks[h] for h in (0, 6, 15, 10)]
            assert receipt_ticks == [1, 2 + extra, 2, 1]
        if kind == "payout":
            source, target = actors[op.choice], actors[1 - op.choice]
            assert PAYEES[source] == target
            assert row["outcome"] in ("transferred", "empty_reserve")
            if row["outcome"] == "transferred":
                assert target not in collectors
                paid[source] += 1
            else:
                p = reports[1 - op.choice]["probabilities"][0]
                close(p, exp((law.GAMMA - 3 - paid[source] / 2) / 16))
                collectors[target] = p
        approval *= prob
    assert all(sim.reserve2[i] == 6 for i in (0, 6, 15, 10))
    assert set(collectors) == set(PAYEES.values()) and sum(paid.values()) == 6
    # Each inventory uses the payees and the field, opening surplus
    # and missing opposite. Never use a load transfer amount here.
    reconstructed = []
    for cut in CUTS:
        cash = sum(paid[h] for h in cut)
        field = sum(fields[h] for h in cut)
        previous = sum(int(original[h]) - 6 for h in cut)
        reconstructed.append((cash + edge * field - previous) / 2 - unit)
    assert reconstructed == crossings
    # Predict all three payments without reading the reserves at the stop.
    # Difference successive nested cuts to isolate each paying home.
    predicted = []
    for region, flux in zip(CUTS, crossings, strict=True):
        old = sum(int(original[h]) - 6 for h in region)
        cost = edge * sum(fields[h] for h in region)
        predicted.append(old + 2 * (flux + unit) - cost)
    counts = [predicted[-1], predicted[1] - predicted[2], predicted[0] - predicted[1]]
    assert counts == [paid[h] for h in PAYEES]
    # A sign-only current always +1 omits the opposing carriage.
    rival = predicted[1] + 2 * (unit - crossings[1])
    assert (rival == paid[10] + paid[15]) == (start2 == 10)
    return dict(
        sign=sign,
        extra_ticks=extra,
        opening2=list(map(int, original[[0, 6, 15, 10]])),
        arrivals=receipt_ticks,
        moves=moves,
        incoming=crossings,
        from_collectors=reconstructed,
        halves=[paid[h] for h in PAYEES],
        predicted_halves=counts,
        sign_only_middle_halves=rival,
        ready_at_empty=[float(collectors[t]) for t in PAYEES.values()],
        work_at_10=list(map(float, detected)),
        through_stop=float(before_tags),
        complete=float(exposure * approval),
    )


def moments(axes, row):
    """From actual collector amounts reconstruct the pre-payout work moments."""
    points = axes[[0, 6, 15, 10]]
    along = points[2] - points[1]
    along /= np.linalg.norm(along)
    direction = points @ along
    # Use each reported bearing as a probe of the three slow directions.
    # A quadratic along the middle contact adds shape sensitivity.
    open_spare = np.array(row["opening2"]) / 2 - 3
    received = np.array([0, *row["halves"][::-1]]) / 2
    homes = received - open_spare - [1, 0, 0, 1]
    endpoint = homes + [0.5, 1, 1, 0.5]
    current = np.array(row["incoming"])
    linear = current @ np.diff(points, axis=0)
    close(endpoint @ points, linear)
    assert np.linalg.matrix_rank(points, tol=1e-10) == 3
    q = direction**2
    expectation = current @ np.diff(q)
    close(endpoint @ q, expectation)
    # Integral of the square of a linearly interpolated coordinate.
    a, b = direction[:-1], direction[1:]
    chord = homes @ q + sum((a * a + a * b + b * b) / 3)
    unresolved = np.diff(direction) ** 2 / 6
    close(chord + sum(unresolved), expectation)
    assert unresolved[1] > 0.08
    return dict(
        first_by_home=(points @ linear).tolist(),
        parallel=float(along @ linear),
        norm=float(np.linalg.norm(linear)),
        second_at_endpoints=float(expectation),
        second_on_chords=float(chord),
        missing_by_contact=unresolved.tolist(),
    )


def withdrawal(graph, sign, q2):
    """Separate control. Undo the second passage before reaching the opposite."""
    sim = stop_energy.opening(graph, sign, 0)
    sim.reserve2[[0, 15]] = [q2, 19 - q2]
    sim.energy2 = sim.total()
    active = {0, 6, 15}
    weight = 1.0
    for a, b in ((0, 6), (6, 15), (15, 6)):
        op = stop_energy.move(sim, a, b, sign)
        weight *= stop_energy.address(sim, op, active)
        if a == 0:
            active.remove(0)
        row, _, probability = stop_energy.read_branch(sim, op, (0, 0, 2, 4))
        weight *= probability
        assert row["outcome"] == "odd"
        if a == 6:
            earlier = row["before"]
    assert row["after"] == earlier
    assert abs(row["before"]["electric"][0]) == 1
    gain = (np.array(row["after"]["reserve2"]) - row["before"]["reserve2"][::-1]) / 2
    close(gain, [0.5, 0.5])
    return dict(
        sign=sign, start2=q2, recovered=gain.tolist(), probability=float(weight)
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph, _, axes = ball.bearings()
    calibration = pair_energy.verify()
    unit = calibration["pair_release"] / 2
    edge = calibration["ledger"][0]["seam_cost"]
    slope = calibration["inverse_price"]
    rows = []
    for sign in (1, -1):
        for extra in (0, 4):
            arms = [compare(graph, sign, q, extra, unit, edge) for q in (8, 9, 10)]
            assert [case["incoming"][1] for case in arms] == [-1, 0, 1]
            for case in arms:
                close(case["work_at_10"], arms[0]["work_at_10"])
                assert case["complete"] > 0
                x = (case["opening2"][0] - 9) / 2
                close(
                    case["through_stop"] / arms[1]["through_stop"],
                    exp(-slope * (2 + extra) * x),
                )
                close(case["complete"] / arms[1]["complete"], exp(-slope * extra * x))
            rows.extend(arms)
    assert abs(rows[0]["work_at_10"][0] - rows[3]["work_at_10"][0]) > 0.004
    profiles = [moments(axes, row) for row in rows]
    assert profiles[0]["parallel"] < 0 < profiles[1]["parallel"]
    for i, profile in enumerate(profiles):
        close(profile["parallel"], profiles[i % 3]["parallel"])
    retraced = [withdrawal(graph, s, q2) for s in (1, -1) for q2 in (8, 9, 10)]
    return dict(
        unit=unit,
        edge=edge,
        cuts=[list(cut) for cut in CUTS],
        rows=rows,
        moments=profiles[:3],
        retraces=retraced,
    )


def verify():
    data = collect()
    stored = json.loads(RECEIPT.read_text())
    np.testing.assert_allclose(
        [r["probability"] for r in data["retraces"]],
        [r["probability"] for r in stored["retraces"]],
        atol=0,
        rtol=1e-10,
    )
    if not same(data, stored):
        raise ValueError("Work across the transit changed")
    for field in ("complete", "through_stop"):
        a, b = ([row[field] for row in panel["rows"]] for panel in (data, stored))
        np.testing.assert_allclose(a, b, atol=0, rtol=1e-10)
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))

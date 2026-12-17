"""One lower delivered to the free two-tag release.

During delivery the prefix series uses the signed shift divided by
the measured charge. The four field readings at the matched appointments
are in the original electric unit. Neither cadence decoder gets the
other one's data or a time index for the appointment.
"""

import json
from itertools import pairwise

import numpy as np

from ....reciprocal_seam.electric import swap_term
from . import end_history, end_records, tap_address, tap_records, tap_track, turn_survey

HERE = tap_address.HERE
INPUT = HERE / "tap_join_records.json"
ROUTE = (0, 16, 32, 35, 33, 44, 38, 39, 36, 148, 151, 149, 157, 154, 155, 153)
HORIZON = 24
Q = -3


def readings():
    row, links, _, c, _ = tap_address.component(2)
    step = tap_records.Field(c, row["corners"])
    assert set(ROUTE).isdisjoint({146, 159, 152})
    runs = [step.zero()]
    for i, j in pairwise(ROUTE):
        left, right = (5, 0) if i < j else (0, 5)
        move = swap_term(left, right, 0)
        assert (move.left, move.right, move.amplitude) == (right, left, 1)
        key = links.index(tuple(sorted((i, j))))
        assert move.flux == (3 if i < j else -3)
        runs.append(step.step(runs[-1], (key, move.flux)))
    pair_links = [
        links.index(tuple(sorted(link)))
        for link in pairwise(tap_address.registration.GUIDE)
    ]
    assert not c[pair_links].any()
    # The same signed stocks feed the same guide cuts as in the
    # two-tag preparation. Off the guide the free field factors.
    assert set(ROUTE).intersection(tap_address.registration.GUIDE) == {153}
    sec, order, _ = end_records.apparatus()
    assert sec.launch()[order[end_records.bodies.PAIRS.index((0, 4))]] == 1
    for i, j in pairwise(tap_address.registration.GUIDE):
        assert runs[-1][0][links.index(tuple(sorted((i, j))))] == 0
    assert tuple(
        sec.exterior[sec.owners.index(i)] for i in tap_address.registration.GUIDE
    ) == (0, 0, 0, 0, -2)
    names = end_records.NAMES
    sensors = [links.index(s) for s in tap_address.TAPS[2]]
    records = [
        {"meter": p, "home": h, "prefixes": [], "marks": {}}
        for h, p in zip(names, sensors, strict=True)
    ]
    scale = tap_records.SCALE
    for t, u in enumerate(runs):
        for panel in records:
            panel["prefixes"].append([])
        for j in range(1 + HORIZON):
            if j:
                u = step.step(u)
            e, _, den = u
            for panel in records:
                a = e[panel["meter"]]
                if j < 18:
                    panel["prefixes"][-1].append(
                        (-2 * a * scale + 3 * den) // (6 * den)
                    )
                if t == len(runs) - 1:
                    for key, n in names[panel["home"]].items():
                        if j == 4 * n:
                            panel["marks"][str(key)] = (2 * a * scale + den) // (
                                2 * den
                            )
    return {
        "source": end_records.source(),
        "charge": Q,
        "precision": scale,
        "material_records_sha256": tap_address.registration.digest(end_history.INPUT),
        "scope": "The lower starts at 0. The colour at 152 and positives at 146 and 159 stay fixed through delivery. Prefix means are in units of minus three, against the parked control. The later field means at privately tagged appointments are raw shifts. After delivery only the guide has free matter exchange. One field step per continuing record is supplied.",
        "readings": records,
    }


def infer(panel, component, scale, charge):
    row, links, _, c, classes = component
    n = 16
    m = len(panel["prefixes"]) - 1
    response = tap_track.responses(c, row["corners"], panel["meter"], HORIZON + m)
    options, idx, proof = tap_track.book(classes, links, response, n + 1)
    labels, miss, _ = tap_track.short(idx[0], panel["prefixes"], options, scale, n, 0)
    # Recover the actual last edge when changing bridge classes.
    entrances = [
        (i, j)
        for a, b in links
        for i, j in ((a, b), (b, a))
        if (idx[i], idx[j]) == tuple(labels[-2:])
    ]
    if len(entrances) != 1:
        raise ValueError("Delivery unresolved")
    last = entrances[0]
    prediction = np.zeros(HORIZON + 1, dtype=np.int64)
    for j, (a, b) in enumerate(pairwise(labels)):
        prediction += charge * options[a][b][m - 1 - j : m + HORIZON - j]
    errors = tap_track.ERROR + (m * abs(charge) + 1) // 2
    gap = int(min(np.diff(np.sort(prediction))))
    if gap <= 2 * errors:
        raise ValueError("Calendar unresolved")
    elapsed = {}
    residuals = []
    for k, value in panel["marks"].items():
        d = abs(value * (tap_track.SCALE // scale) - prediction)
        hits = np.flatnonzero(d <= errors)
        if len(hits) != 1:
            raise ValueError("Field time ambiguous or inconsistent")
        elapsed[k] = int(hits[0])
        residuals.append(int(min(d)))
    timing = [elapsed[key] for key in sorted(elapsed)]
    return {
        "classes": labels,
        "entrance": list(last),
        "minimum_step_gap": proof["gap_at_cut"],
        "max_prefix_error": miss / tap_track.SCALE,
        "predictions": (prediction / tap_track.SCALE).tolist(),
        "gap": gap / tap_track.SCALE,
        "radius": errors / tap_track.SCALE,
        "max_mark_error": max(residuals) / tap_track.SCALE,
        "field_writes": elapsed,
        "sorted_private_codes": sorted(elapsed),
        "writes_in_code_order": timing,
    }


def compare(writes, epochs):
    if set(writes) != set(epochs) or writes["0"] != epochs["0"] or epochs["0"] != 0:
        raise ValueError("Mismatched appointments")
    rates = {writes[k] / n for k, n in epochs.items() if n}
    if len(rates) != 1 or min(rates) <= 0:
        raise ValueError("No common cadence")
    return rates.pop()


def make():
    raw = json.loads(INPUT.read_bytes())
    arc = json.loads(turn_survey.DATA.read_bytes())
    records = json.loads(end_history.INPUT.read_bytes())
    if raw["source"] != records["source"] or raw[
        "material_records_sha256"
    ] != tap_address.registration.digest(end_history.INPUT):
        raise ValueError("Different preparation")
    component = tap_address.component(2)
    graph = turn_survey.circuit(arc["arcs"])
    output = []
    for panel in raw["readings"]:
        result = infer(panel, component, raw["precision"], raw["charge"])
        if result["entrance"] != [155, 153]:
            raise ValueError("Did not observe the registered delivery")
        key = str(panel["home"])
        x = turn_survey.decode(arc["teams"][key], graph)[0]
        pos = x[[graph[1].index(k) for k in tap_address.registration.GUIDE]]
        body = end_history.decode(
            panel["home"], records["homes"][key], records["scale"], pos
        )
        epochs = body["clock"]["elapsed_sweeps"]
        rate = compare(result["field_writes"], epochs)
        field_steps = np.diff(sorted(result["field_writes"].values()))
        vel = np.diff(body["positions"], axis=0) / field_steps[:, None, None]
        np.testing.assert_allclose(vel * rate, body["velocity_per_sweep"], atol=1e-12)
        result.update(
            {
                "material_home": panel["home"],
                "field_link": list(component[1][panel["meter"]]),
                "material_sweeps": epochs,
                "field_writes_per_sweep": rate,
                "modular_units_per_field_write": [
                    v / rate for v in body["clock"]["sweep_in_modular_units"]
                ],
                "velocity_per_field_write": vel.tolist(),
            }
        )
        output.append(result)
    return {
        "source": raw["source"],
        "records_sha256": tap_address.registration.digest(INPUT),
        "scope": "Field cadence compared with the two-mode clock at four masked appointments. Timing is supplied to the generator. Exterior field and guide factor, with no claim of force or optical speed.",
        "maximum_post_delivery_writes": HORIZON,
        "teams": output,
    }


if __name__ == "__main__":
    import sys

    print(
        json.dumps(
            readings() if "--records" in sys.argv else make(), indent=1, allow_nan=False
        )
    )

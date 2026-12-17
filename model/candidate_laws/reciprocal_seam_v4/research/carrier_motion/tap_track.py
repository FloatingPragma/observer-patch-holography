"""Short stopped field comparisons and a separate exact one-window decoder."""

import json
from itertools import combinations

import numpy as np

from . import tap_address as address
from . import turn_survey

HERE = address.HERE
INPUT = HERE / "tap_records.json"
SCALE = 10**6
# One unit for the difference of two independently rounded reference rates.
ERROR = 200
MATCH = 4 * ERROR + 1


def responses(c, corners, sensor, horizon):
    """All single moves at the selected link by reciprocity of the electric block.

    The polynomial recurrence is computed on integers with a common scale.
    It is independent of the two first-order updates used in the launches.
    """
    base = address.denominator(corners)
    rate = np.array([base * 2 // (3 * k) for k in corners], dtype=object)
    a, b = np.nonzero(c)
    s = c[a, b].astype(object)
    present = np.zeros(len(c), dtype=object)
    present[sensor] = 1
    previous = present.copy()
    den = 1
    rows = []
    for _ in range(horizon):
        temp = np.zeros(len(corners), dtype=object)
        np.add.at(temp, b, s * present[a])
        flow = np.zeros(len(c), dtype=object)
        np.add.at(flow, a, s * (rate * temp)[b])
        present, previous = (2 * present - previous) * base - flow, present * base
        den *= base
        rows.append(((2 * present * SCALE + den) // (2 * den)).astype(np.int64))
    return np.array(rows)


def book(classes, links, response, n):
    idx = {i: group[0] for group in classes for i in group}
    entries = {
        i: {i: np.zeros(len(response), dtype=np.int64)} for i in set(idx.values())
    }
    for k, (a, b) in enumerate(links):
        for i, j, sign in ((idx[a], idx[b], -1), (idx[b], idx[a], 1)):
            word = sign * response[:, k]
            if j in entries[i]:
                np.testing.assert_array_equal(word, entries[i][j])
            entries[i][j] = word
    # Check every distinct next class from every possible current class.
    matches = []
    for values in entries.values():
        for f, g in combinations(values.values(), 2):
            d = abs((f[:n] - f[0]) - (g[:n] - g[0]))
            matches.append(d)
    worst = np.min(np.maximum.accumulate(np.array(matches), axis=1), axis=0)
    first = np.flatnonzero(worst > 2 * MATCH)
    if len(first) == 0:
        raise ValueError("The measurement cannot separate all alternatives")
    return (
        entries,
        idx,
        {
            "comparisons": len(matches),
            "smallest_gap": float(worst[-1] / SCALE),
            "sufficient_lags": int(first[0]),
            "preceding_gap": float(worst[first[0] - 1] / SCALE),
            "gap_at_cut": float(worst[first[0]] / SCALE),
        },
    )


def short(start, scores, entries, scale, n, late):
    # No destination, auxiliary bit, exact residue, hidden route or
    # counterpart reading enters the classification of this sequence.
    raw = np.asarray(scores, dtype=np.int64)
    if raw.ndim != 2 or SCALE % scale or raw.shape[1] < n + 2:
        raise ValueError("Insufficient electric observations")
    values = raw[:, : n + 2] * (SCALE // scale)
    classes = [start]
    prediction = 0
    discrepancy = 0
    for t in range(1, len(values)):
        delta = values[t, : n + 1] - values[t - 1, 1 : n + 2]
        y = delta - delta[0]
        matched = []
        for dest, pattern in entries[classes[-1]].items():
            miss = int(max(abs(y - (pattern[: n + 1] - pattern[0]))))
            if miss <= MATCH:
                matched.append((dest, miss, pattern))
        if len(matched) != 1:
            raise ValueError("Ambiguous or incompatible electric history")
        dest, err, pred = matched[0]
        discrepancy = max(discrepancy, err)
        classes.append(dest)
        prediction += int(pred[len(values) - 1 - t + late])
    return classes, discrepancy, prediction


def resolve(labels, bits, groups):
    out = []
    for rep, answers in zip(labels, bits, strict=True):
        if len(answers) != 3 or not all(x in (0, 1) for x in answers):
            raise ValueError("Missing or malformed binary cut")
        idx = sum(v << i for i, v in enumerate(answers))
        if idx >= len(groups[rep]):
            raise ValueError("Cut outside class")
        out.append(groups[rep][idx])
    return out


def decode(raw, cert, tap, component):
    row, links, _, c, classes = component
    sensor = links.index(tuple(cert["taps"][tap]["link"]))
    later = raw["later_wait"]
    length = max(len(v["shared_bits"]) for v in raw["trials"].values())
    response = responses(c, row["corners"], sensor, later + length)
    entries, lookup, control = book(classes, links, response, 65)
    n = control["sufficient_lags"]
    groups = {g[0]: g for g in classes}
    runs = {}
    for key, value in raw["trials"].items():
        panel = value["receivers"][tap]
        if panel["tap"] != sensor:
            raise ValueError("Wrong receiver")
        labels, miss, pred = short(
            lookup[value["release"]], panel["scores"], entries, raw["scale"], n, later
        )
        result = [groups[x] for x in labels]
        # Only the final window enters this exact check.
        exact = address.locate(cert, tap, value["release"], panel["exact_residues"])
        if result[-1] != exact:
            raise ValueError("Two readers disagree on the possible ends")
        check = panel["held"] * (SCALE // raw["scale"])
        if abs(pred - check) > ERROR + len(labels):
            raise ValueError("Late prediction failed")
        runs[key] = {
            "classes": result,
            "exact_end": exact,
            "with_cuts": resolve(labels, value["shared_bits"], groups),
            "max_matching_error": miss / SCALE,
            "predicted_late": pred / SCALE,
            "measured_late": check / SCALE,
        }
    return {"sensor": list(links[sensor]), "control": control, "cases": runs}


def tracks(answers):
    data = json.loads(turn_survey.DATA.read_bytes())
    graph = turn_survey.circuit(data["arcs"])
    frames = [turn_survey.decode(data["teams"][key], graph) for key in ("152", "153")]
    rot, shift, _ = turn_survey.match(graph, *frames)
    paths = {}
    for key, first in answers[0]["cases"].items():
        second = answers[1]["cases"][key]
        if (
            first["classes"] != second["classes"]
            or first["with_cuts"] != second["with_cuts"]
        ):
            raise ValueError("Conflicting destination records")
        idx = [graph[1].index(i) for i in first["with_cuts"]]
        x, y = [frame[0][idx] for frame in frames]
        v, w = np.diff(x, axis=0), np.diff(y, axis=0)
        paths[key] = {
            "all_singletons": all(len(x) == 1 for x in first["classes"]),
            "position_error": float(abs(x @ rot + shift - y).max()),
            "velocity_error": float(abs(v @ rot - w).max()),
            "least_motion_singular": float(np.linalg.svd(v, compute_uv=False)[-1]),
            "first_positions": x.tolist(),
            "second_positions": y.tolist(),
            "first_velocities": v.tolist(),
            "second_velocities": w.tolist(),
        }
    return paths


def make():
    raw = json.loads(INPUT.read_bytes())
    cert = json.loads(address.SAVE.read_bytes())["levels"][1]
    if any(raw["source"][k] != cert[k] for k in raw["source"]):
        raise ValueError("Different release")
    component = address.component(2)
    classes = component[-1]
    for bit, subset in enumerate(raw["cut_sets"]):
        expected = {g[j] for g in classes for j in range(len(g)) if (j >> bit) & 1}
        if set(subset) != expected:
            raise ValueError("Cut mismatch")
    answers = [decode(raw, cert, s, component) for s in (0, 1)]
    return {
        "source": raw["source"],
        "scope": "A single scalar field history at each of two receivers. Independent decoded class histories. Three shared binary cut totals resolve the ambiguous addresses. Survey frames belong to 152 and 153. Velocity per matched continuing record.",
        "readings_sha256": address.registration.digest(INPUT),
        "proof_sha256": address.registration.digest(address.SAVE),
        "turns_sha256": address.registration.digest(turn_survey.DATA),
        "allowed_mean_error": ERROR / SCALE,
        "template_match_radius": MATCH / SCALE,
        "receivers": answers,
        "tracks": tracks(answers),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))

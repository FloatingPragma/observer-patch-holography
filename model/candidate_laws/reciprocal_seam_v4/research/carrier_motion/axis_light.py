"""A finite cross-calibration between trits, oriented circuits and material arms.

Train on one set of anonymous electric pulses. Apply the learned times to
the other receiver's actual circuit responses with only binary colour tags.
Open the two complete position reconstructions after the field prediction.
"""

import json
from fractions import Fraction as F
from math import sqrt

import numpy as np

from . import lap_map, lap_tapes, registration, rim_positions, tap_address, turn_survey

HERE = registration.HERE
Q = 10**10
H = sqrt((5 - sqrt(5)) / 10)
GUIDE = (152, 288, 291)
TAPS = tap_address.TAPS[2]
NORMAL_REFS = ((0, 3), (0, 64), (0, 16))


def launch_tags(archive):
    # Only the two in-plane comparisons at home 152, after the
    # four-dot calibration. An independent audit checks the lift.
    team = archive["teams"]["152"]
    refs = list(map(tuple, team["references"]))
    refs = [refs.index(x) for x in NORMAL_REFS[:2]]
    gram = turn_survey.table(np.array(team["outcomes"])[:, refs])[0]
    table = {
        tuple(e): int(max(abs(p)) < 0.75)
        for e, p in zip(archive["arcs"], gram, strict=True)
    }
    return table


def train(panel, scale, eps=lap_map.EPS):
    # No circuit names, orientations, moments of colour or route data.
    # The unmeasured dependence has all its coordinates nonzero, so
    # dropping one column is safe if this inverse passes.
    data = np.asarray(panel["triples"], dtype=np.int64)[:, :, :-1]
    z = 2 * data[:, 1] - data[:, 0] - data[:, 2]
    n = z.shape[1]
    R = np.rint(Q * np.linalg.pinv(z / scale, rcond=1e-8)).astype(np.int64)
    code = R.astype(object)
    resid = code @ z.astype(object)
    resid[np.diag_indices(n)] -= scale * Q
    norm = F(int(max(abs(code).sum(axis=1))), Q)
    delta = F(int(max(abs(resid).sum(axis=1))), scale * Q) + 4 * eps * n * norm
    if delta >= 1:
        raise ValueError("the training histories miss a circuit direction")
    # Cold initial pulse is an exact signed unit or zero.
    target = np.rint(data[0, 0] / scale).astype(int)
    if max(abs(target * scale - data[0, 0])) > float(eps) * scale:
        raise ValueError("unresolved cold sign")
    weights = target @ code
    weight_norm = F(int(abs(weights).sum()), Q)
    error = weights @ z.astype(object) - scale * Q * target.astype(object)
    radius = F(int(abs(error).sum()), Q * scale) + 4 * n * eps * weight_norm
    # A left inverse corrects this row with l1 cost at most norm/(1-delta).
    budget = radius * norm / (1 - delta)
    return np.array(weights, dtype=np.int64), {
        "inverse_norm": float(norm),
        "defect": float(delta),
        "weight_norm": float(weight_norm),
        "correction_bound": float(budget),
    }


def field(weights, cert, panel, scale, source, eps=lap_map.EPS):
    raw = np.array(panel["triples"], dtype=float) / scale
    a = weights / Q
    y = raw @ source
    gap = float(eps) * sum(abs(source))
    # These two selected contact ends have equal binary tags.
    pred = -H / 2 * (a @ y[:, 1])
    err = (
        H
        / 2
        * (
            (max(abs(y[:, 1])) + gap) * cert["correction_bound"]
            + gap * cert["weight_norm"]
        )
        + 1e-10
    )
    return {
        "normal_prediction": float(pred),
        "field_radius": float(err),
        "wrong_stop": float(-H / 2 * (a @ y[:, 0])),
        "no_reversals": float(-H / 2 * (abs(a) @ y[:, 1])),
        "minimum_determinant": float((abs(pred) - err) / sqrt(5)),
    }


def check_lift(team, arcs, table):
    # This opens all three material returns only to check the two-tag
    # calibration. It never enters the temporal inverse.
    readings = turn_survey.table(team["outcomes"])[0]
    refs = list(map(tuple, team["references"]))
    loc = {tuple(a): i for i, a in enumerate(arcs)}
    basis = np.linalg.cholesky(readings[[loc[p] for p in refs]])
    tips = np.linalg.solve(basis, readings.T).T
    a, c, b = tips[[loc[p] for p in NORMAL_REFS]]
    n = np.cross(a, c)
    n = n * np.sign(n @ b) / np.linalg.norm(n)
    mask = np.array([table[tuple(e)] for e in arcs])
    high = np.unique(np.round(tips[mask == 1], 12), axis=0)
    assert len(high) == 2 and abs(high[0] @ high[1] + 1 / sqrt(5)) < 1e-10
    assert max(abs(tips @ n - mask * H)) < 1e-11
    assert max(abs(np.linalg.norm(tips, axis=1) - 1)) < 1e-11
    return n


def contrast(x, n, names, pair):
    i, j = [names.index(a) for a in pair]
    return float((x[j] - x[i]) @ n)


def material_reference(turns, table, links, flags):
    # Independent colour survey at 153. Certify integer normal residuals.
    graph = turn_survey.circuit(turns["arcs"])
    team = turns["teams"]["153"]
    n = check_lift(team, turns["arcs"], table)
    heights = turn_survey.decode(team, graph)[0] @ n
    a = np.rint(heights * (2 * Q / H)).astype(np.int64)
    i, j = np.array([[graph[1].index(x) for x in pair] for pair in links]).T
    residual = np.zeros(len(heights), dtype=np.int64)
    r = a[j] - a[i] - Q * flags
    np.add.at(residual, j, r)
    np.add.at(residual, i, -r)
    # A cut of the error at any value between the two endpoints has
    # only nonnegative outward drops. The selected edge cannot exceed
    # half the sum of absolute residuals.
    bound = H * abs(residual).sum() / (4 * Q) + 1e-12
    assert bound < 1e-6
    return {
        edge: (H * (a[j[k]] - a[i[k]]) / (2 * Q), bound)
        for k, edge in enumerate(links)
        if edge in TAPS
    }


def reserve(weights, cert, clock, source):
    # No field outcomes from the receiving side enter this choice.
    a = weights / Q
    first = int(np.searchsorted(clock, len(source)))
    t = first + int(np.argmax(abs(a[first:])))
    j = int(np.argmax(abs(source)))
    if abs(a[t]) <= cert["correction_bound"] or source[j] == 0:
        raise ValueError("no resolved reserve coefficient")
    return t, j


def invert(centres, slot, weights, cert, source, target, eps=lap_map.EPS):
    # The reserved cell is a genuine hole in the input. The amplitude
    # estimate is used only to enlarge the row error before inversion.
    t, j = slot
    if not np.isnan(centres[t, j]):
        raise ValueError("open reserve")
    y = np.nan_to_num(centres) @ source
    a = weights / Q
    height, radius = target
    value = (-height * 2 / H - a @ y) / (a[t] * source[j])
    b = cert["correction_bound"]
    err = max(abs(y)) + abs(value * source[j])
    noise = (cert["weight_norm"] + b) * float(eps) * sum(abs(source))
    bound = (b * err + noise + radius * 2 / H + 1e-10) / (
        abs(source[j]) * (abs(a[t]) - b)
    )
    return [float(value), float(bound)]


def check_reserve(panel, scale, slot, forecast, flat, clock):
    t, j = slot
    reading = float(panel["triples"][t][1][j] / scale)
    if abs(forecast[0] - reading) > forecast[1] + float(lap_map.EPS):
        raise ValueError("withheld electric amplitude disagrees")
    if abs(flat[0] - reading) <= flat[1] + float(lap_map.EPS):
        raise ValueError("planar alternative unresolved")
    return {
        "write": clock[t],
        "launch_index": j,
        "measured": reading,
        "predicted_and_radius": forecast,
        "planar_and_radius": flat,
    }


def audit(reports, turns, table):
    geometry = turn_survey.circuit(turns["arcs"])
    material = json.loads(rim_positions.DATA.read_bytes())
    assert material["source"] == turns["source"]
    points, _, _, bounds = rim_positions.recover(material)
    names = geometry[1]
    assert names == material["targets"]
    for i, key in enumerate(["152", "153"]):
        team = turns["teams"][key]
        n = check_lift(team, turns["arcs"], table)
        relay = turn_survey.decode(team, geometry)[0]
        arms = np.diff(relay[[names.index(q) for q in GUIDE]], axis=0)
        assert max(abs(arms @ n)) < 1e-11
        assert abs(np.linalg.norm(np.cross(*arms)) - 1 / sqrt(5)) < 1e-11
        radius = 2 * bounds["panels"][i]["position_radius"]
        for report in reports:
            pair = report["receiver"]
            direct = contrast(relay, n, names, pair)
            measured = contrast(points[i], n, names, pair)
            tolerance = report["field_radius"] + radius
            if (
                abs(direct - report["normal_prediction"]) > report["field_radius"]
                or abs(measured - report["normal_prediction"]) > tolerance
            ):
                raise ValueError("held material arm disagrees")
            report[key] = {
                "material": direct,
                "stopped": measured,
                "stopped_radius": radius,
            }


def make(mounted=False):
    raw = lap_map.samples()
    survey = raw["surveys"][1]
    assert survey["level"] == 2 and survey["centres"] == list(range(1, 2060, 11))
    panels = survey["panels"]
    locked = [train(p, raw["scale"]) for p in panels]
    turns = json.loads(turn_survey.DATA.read_bytes())
    row, links, _, c, _ = tap_address.component(2, mounted)
    info = turns["source"]
    for k in ("archive_sha256", "manifest_sha256"):
        assert row[k] == info[k] == survey[k]
    table = launch_tags(turns)
    flags = np.array([table[i, j] - table[j, i] for i, j in links])
    mismatch = c.T @ flags
    assert max(abs(mismatch)) == 1
    source = 2 * mismatch / (3 * np.array(row["corners"]))
    material = material_reference(turns, table, links, flags)
    outputs = []
    for i, (weights, cert) in enumerate(locked):
        other = 1 - i
        receiver = TAPS[other]
        assert flags[links.index(receiver)] == 0
        assert list(receiver) == panels[other]["link"]
        perm, sign = lap_tapes.program(2, other, c.shape[1])
        g = sign * source[perm]
        slot = reserve(weights, cert, survey["centres"], g)
        centres = np.array(panels[other]["triples"])[:, 1] / raw["scale"]
        centres[slot] = np.nan
        y = invert(centres, slot, weights, cert, g, material[receiver])
        flat = invert(centres, slot, weights, cert, g, (0.0, 0.0))
        held = check_reserve(
            panels[other], raw["scale"], slot, y, flat, survey["centres"]
        )
        record = field(weights, cert, panels[other], raw["scale"], g)
        record["withheld"] = held
        record["material_grid_allowance"] = float(material[receiver][1])
        outputs.append(
            {
                "receiver": list(receiver),
                "training_contact": panels[i]["link"],
                "certificate": cert,
                **record,
            }
        )
    audit(outputs, turns, table)
    return {
        "source": info,
        "files": {
            p.name: registration.digest(p)
            for p in (turn_survey.DATA, rim_positions.DATA, lap_map.DATA)
        },
        "raised_ends": sum(table.values()),
        "mismatches": int(np.count_nonzero(flags)),
        "active_tours": np.flatnonzero(mismatch).tolist(),
        "height": H,
        "observations": outputs,
        "scope": "Level 2. Prepared continuing pulses and colour comparisons on the same enrolments. Arm projection in material units.",
    }


if __name__ == "__main__":
    import sys

    print(json.dumps(make("--mounted" in sys.argv), indent=1, allow_nan=False))

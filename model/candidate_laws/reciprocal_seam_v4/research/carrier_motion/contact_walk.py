"""Reconstruct motion separately from the two banks of presence records.

Neither bank gets the other bank's answers, a shared clock axis or a
position list. Its input includes the enrolled contact order at each
end and the pass and phase calibrations on repeated copies.
"""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import pairwise

import numpy as np

from . import visit_clock
from .registration import HERE, digest

NAMES = visit_clock.NAMES
BANKS = ("ACEFG", "BD")
PILOTS = ([0, 1, 4], [5, 8, 9])
ALIGN = ("AB", "BF", "DE")
WITHHELD = ("BC", "CD", "DG")


def programme(rec):
    return {k: "".join(b for _, b, _ in row) for k, row in rec["local_program"].items()}


def infer_launch(order, bank):
    """A bank's own home readings and its signed changes alone.

    A first gain must have come from its recorded partner. It is the
    earliest change in the contact partial order. Only a completely
    blank record leaves several possible starts.
    """
    home = [a for a, row in bank.items() if row[0] == "1"]
    if home:
        assert len(home) == 1
        return home
    touched = []
    for a, seq in bank.items():
        for j, (left, right) in enumerate(pairwise(seq)):
            if left != right:
                sweep, k = divmod(j, len(order[a]))
                b = order[a][k]
                touched.append((sweep, "".join(sorted((a, b))), b))
    if not touched:
        return [a for a in order if a not in bank]
    # Compare only changes sharing a holder in a given sweep. In the
    # one-mark protocol each consecutive pair of changes shares an end.
    first = []
    for sweep, edge, peer in touched:
        prior = False
        for t, other, _ in touched:
            if t < sweep:
                prior = True
            if t != sweep or edge == other:
                continue
            for u in set(edge) & set(other):
                earlier = other.replace(u, "")
                later = edge.replace(u, "")
                if order[u].index(earlier) < order[u].index(later):
                    prior = True
        if not prior:
            first.append(peer)
    assert len(first) == 1
    return first


def follow(order, bank, start, cycles, limits=None):
    # Each edge receipt names the visit ordinal of the partner as well
    # as the local ordinal. Follow just the successive contacts involving
    # the marked holder. There is no need to sort disjoint appointments.
    at = start
    index = 0
    history = []
    used = set()
    assert all((s[0] == "1") == (a == at) for a, s in bank.items())
    assert all(len(seq) == 1 + cycles * len(order[u]) for u, seq in bank.items())
    while index < cycles * len(order[at]):
        sweep, k = divmod(index, len(order[at]))
        other = order[at][k]
        # A terminal exposure may fall partway through the last pass.
        # Count every scheduled visit at this link, including those at
        # which the mark was elsewhere.
        if limits is not None and sweep >= limits[at + other]:
            return history
        peer_index = sweep * len(order[other]) + order[other].index(at)
        here = at in bank
        a, b, j = (at, other, index) if here else (other, at, peer_index)
        before, after = map(int, bank[a][j : j + 2])
        assert before == int(here) and (a, j) not in used
        used.add((a, j))
        delta = after - before
        end = other if delta else at
        history.append((at, end, a + b, delta))
        index = (peer_index if delta else index) + 1
        at = end
    for a, seq in bank.items():
        for j, entry in enumerate(pairwise(seq)):
            if (a, j) not in used:
                assert entry == ("0", "0")
    return history


def filters(record):
    # Use only the receiver's joint pass frequencies and its own fraction
    # of arrivals. Opposite signs are measured on separate copies.
    rates = np.array(record["joint"]) / np.array(record["arrival"])[:, None]
    return np.stack(np.split(rates, 2, axis=1))


def basis(rates, pilot):
    g = rates[0] - rates[1]
    unit = np.linalg.cholesky(g[np.ix_(pilot, pilot)])
    n = np.linalg.solve(unit, g[pilot]).T
    assert abs(n @ n.T - g).max() < 1e-11
    assert abs(n.T @ n - 4 * np.eye(3)).max() < 1e-11
    return n


def responses(program, team, rates, pilot):
    answers = {}
    for a in team:
        n = basis(filters(rates[a]), pilot)
        for _, b, p in program[a]:
            answers[a + b] = n[p]
    return answers


def direction(edge, answers):
    if edge in answers:
        return answers[edge]
    return -answers[edge[::-1]]


def initial(answers, home):
    # Calibrate each bank with an independently chosen origin. The
    # six physical link responses have no chart coordinates attached.
    points = {home: np.zeros(3)}
    while len(points) < 7:
        count = len(points)
        for (a, b), axis in answers.items():
            if a in points and b not in points:
                points[b] = points[a] + axis
            elif b in points and a not in points:
                points[a] = points[b] - axis
        assert len(points) > count
    return np.array([points[a] for a in NAMES])


def integrate(history, answers, intervals):
    increments = np.array([-delta * answers[edge] for _, _, edge, delta in history])
    times = np.array([intervals[edge] for _, _, edge, _ in history])
    return (
        np.vstack([np.zeros(3), increments.cumsum(axis=0)]),
        np.r_[0.0, times.cumsum()],
        increments / times[:, None],
    )


def frame(answers):
    ref = [np.array([direction(e, reads) for e in ALIGN]) for reads in answers]
    transform = np.linalg.solve(*ref)
    assert abs(transform @ transform.T - np.eye(3)).max() < 1e-11
    mismatch = max(
        np.linalg.norm(direction(e, answers[0]) @ transform - direction(e, answers[1]))
        for e in WITHHELD
    )
    assert mismatch < 1e-12
    return transform, float(mismatch)


def run():
    rec = visit_clock.read()
    order = programme(rec)
    timing = json.loads((HERE / "visit_clock.json").read_bytes())
    assert digest(visit_clock.FILE) == timing["visit_sha256"]
    calibrated = timing["trials"][1]["paired_filters"]
    intervals = visit_clock.read_times(calibrated, timing["phase_checks"])
    measurements = HERE / "walk_polarization.json"
    rates = json.loads(measurements.read_bytes())["terminal"]
    banks = [
        responses(rec["local_program"], team, rates, pilot)
        for team, pilot in zip(BANKS, PILOTS, strict=True)
    ]
    q, miss = frame(banks)
    # The two origins A,B are joined by an alignment edge. Only this
    # edge and the three alignment directions enter the transformation.
    b = -direction("AB", banks[0]) @ q
    sites = [initial(x, k) for x, k in zip(banks, "AB", strict=True)]
    assert abs(sites[0] @ q + b - sites[1]).max() < 1e-11
    trials = {}
    example = None
    for cycles, table in enumerate(("one", "two"), 1):
        tally = Counter()
        hidden = [F(0), F(0)]
        errors = np.zeros(3)
        path_weights = {}
        for launch, rows in rec[table].items():
            assert sum(F(1, d) for d, *_ in rows) == 1
            for den, bank1, bank2 in rows:
                tally["histories"] += 1
                estimates = []
                written = []
                for i, bank in enumerate((bank1, bank2)):
                    choices = infer_launch(order, bank)
                    assert launch in choices
                    if len(choices) > 1:
                        hidden[i] += F(1, 7 * den)
                        tally["ambiguous_" + BANKS[i]] += 1
                        assert all(set(seq) == {"0"} for seq in bank.values())
                    h = follow(
                        order, bank, choices[0] if len(choices) == 1 else launch, cycles
                    )
                    if any(row[-1] for row in h):
                        assert len(choices) == 1
                    track = launch + "".join(r[1] for r in h)
                    assert den == 2 ** len(h)
                    written.append(track)
                    x, t, v = integrate(h, banks[i], intervals)
                    x += sites[i][NAMES.index(launch)]
                    assert (
                        abs(x - sites[i][[NAMES.index(k) for k in track]]).max() < 1e-11
                    )
                    estimates.append((x, t, v))
                assert written[0] == written[1]
                # The locations and velocities above are reconstructed separately.
                (x, t, v), (u, s, w) = estimates
                errors = np.maximum(
                    errors,
                    [abs(x @ q + b - u).max(), abs(t - s).max(), abs(v @ q - w).max()],
                )
                if len(set(track)) > 1:
                    tally["with_crossing"] += 1
                if np.linalg.matrix_rank(v, tol=1e-9) == 3:
                    tally["noncoplanar"] += 1
                if cycles == 1 and track == "BCDDG":
                    steps = np.diff(x, axis=0)[[0, 1, 3]]
                    example = {
                        "logs": [bank1, bank2],
                        "conditional_probability": str(F(1, den)),
                        "track": track,
                        "contact_times": t.tolist(),
                        "first_positions": x.tolist(),
                        "second_positions": u.tolist(),
                        "first_velocities": v.tolist(),
                        "second_velocities": w.tolist(),
                        "net_range": float(np.linalg.norm(x[-1] - x[0])),
                        "crossing_gram": (steps @ steps.T).tolist(),
                        "determinant": float(np.linalg.det(steps @ steps.T)),
                    }
                assert track not in path_weights
                path_weights[track] = str(F(1, den))
        trials[table] = {
            **tally,
            "uniform_ambiguity": [str(f) for f in hidden],
            "max_position_clock_velocity_errors": errors.tolist(),
            "conditional_by_launch": path_weights,
        }
    assert example is not None
    return {
        "manifest_sha256": rec["manifest_sha256"],
        "clock_sha256": digest(HERE / "visit_clock.json"),
        "calibration": list(ALIGN),
        "origins": ["A", "B"],
        "held": list(WITHHELD),
        "pass_sha256": digest(measurements),
        "rotation_or_reflection": q.tolist(),
        "translation": b.tolist(),
        "max_held_displacement_error": miss,
        "walk": example,
        "runs": trials,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))

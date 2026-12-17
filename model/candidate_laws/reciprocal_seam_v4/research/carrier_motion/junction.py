"""Level 3. Test independent departures and mean velocities using a single colour."""

import json
from itertools import product

import numpy as np

from ...dynamics import Sector
from . import flight, survey
from .registration import HERE, source

HUB = 726
LEAVES = (1049, 727, 732)
SITES = (HUB, *LEAVES)
EXTERIOR = {(1048, 1051): 1, (1051, 1049): 2, (1049, 1054): 3}
PILOTS = {726: (0, 1, 4), 1049: (5, 8, 9)}


def registration():
    info, graph, links, tags = source(3)
    tree = next(
        c
        for c in json.loads((HERE / "registration.json").read_text())[2]["cases"]
        if c["root"] == HUB
    )
    assert {tuple(e) for e in tree["contacts"]} == {(HUB, j) for j in LEAVES}
    assert all(graph.has_edge(*e) for e in EXTERIOR)
    assert all(
        (tags[i, j] >> 4) == 1 for i, j in (*EXTERIOR, *map(tuple, tree["contacts"]))
    )
    info.update(
        sites=list(SITES),
        priority=[links[HUB, j][1] for j in LEAVES],
        mouths=[[links[HUB, j][0], links[j, HUB][0]] for j in LEAVES],
        exterior=[[i, j, f] for (i, j), f in EXTERIOR.items()],
    )
    assert info["priority"] == [9, 12, 13]
    return info


def apparatus(origin, colour=1):
    s = Sector(
        [(HUB, j) for j in LEAVES],
        {i: colour if i == origin else 0 for i in SITES},
        [int(j == 1049) - int(j == origin) for j in LEAVES],
    )
    order = [
        next(k for k, w in enumerate(s.words) if w[s.owners.index(i)] == colour)
        for i in SITES
    ]
    assert s.layers == ((0,), (1,), (2,))
    return s, order


def pilots():
    p = flight.spectrum()
    bank = {}
    for origin, settings in PILOTS.items():
        # Distinct launches for all colour components, including their joint phase.
        delivered = []
        for c in (1, 2, 3):
            s, order = apparatus(origin, c)
            delivered.append([s.evolve(t)[order] for t in range(4)])
        amp = np.stack(delivered, axis=-1)
        stations = {}
        for k, t in enumerate(flight.firsts(amp)):
            stations[str(SITES[k])] = {
                "first": t,
                "axes": [flight.analyse(p, p[m], amp[t, k]) for m in settings],
            }
        bank[str(origin)] = {"axes": list(settings), "stations": stations}
    return bank


def trials():
    s, order = apparatus(HUB)
    field = np.array(s.fluxes)[order]
    sharp = np.eye(4, dtype=complex)

    def read(v):
        # The rows concern independent copies stopped at release or after a period.
        amps = [v, s.evolve(3, initial=v[np.argsort(order)])[order]]
        prob = abs(np.array(amps)) ** 2
        return np.column_stack((prob, prob @ field))

    singles = np.array([read(v) for v in sharp])
    pairs, calibration = [], []
    for k, j in enumerate(LEAVES, start=1):
        rows, rates = [], []
        for start, other in [(0, k), (k, 0)]:
            # Isolate this pair for one comparison before release. Its two
            # possible fields are precisely those in the common full sector.
            a = Sector(
                [(HUB, j)],
                {HUB: int(start == 0), j: int(start == k)},
                [int(field[start, k - 1])],
            )
            stay, switch = a.evolve(1)
            p = float(abs(switch) ** 2)
            if a.electric[0] == a.electric[1]:
                # At resonance the specified quarter turn gives exactly 1/2.
                # A one-ulp excess would make the sharp trial weight negative.
                assert abs(p - 0.5) < 1e-14
                p = 0.5
            weight = 1 / (2 * (1 - p))
            assert 0 < weight <= 1
            rates.append(p)
            v = stay * sharp[start] + switch * sharp[other]
            rows.append(weight * read(v) + (1 - weight) * singles[other])
        calibration.append(rates)
        pairs.append(rows)

    def mix(knobs, shift):
        # The six signed pair settings keep all initial frequencies fixed.
        # Surplus sharp trials allow a separate change in the starting centre.
        a = np.array([1, 3, 3, 3]) / 16 + np.array(shift)
        b = np.array(knobs)
        assert min(a) >= 0 and max(abs(b)) <= 1 and abs(sum(shift)) < 1e-12
        u = np.einsum("i,ijk->jk", a, singles)
        for x, (positive, negative) in zip(b, pairs, strict=True):
            u += ((1 + x) * positive + (1 - x) * negative) / 16
        return {"knobs": list(knobs), "shift": list(shift), "read": u.tolist()}

    zero = [0] * 4
    cases = [mix(t, zero) for t in product((-1, 1), repeat=3)]
    cases += [
        mix([0, 0, 0], zero),
        mix([0.5, -0.75, 1 / 3], [1 / 64, -1 / 64, 2 / 64, -2 / 64]),
    ]
    return {
        "columns": "Presence in site order, then outward field in leaf order. First row at release, second after three own writes.",
        "single": singles.tolist(),
        "isolated_switch": calibration,
        "balanced_pairs": np.array(pairs).tolist(),
        "mixtures": cases,
    }


def decode(data):
    # Here only the deposited observations enter, with no Sector or cell coordinates.
    def vectors(who):
        stations = data["origins"][str(who)]["stations"]

        def y(i, p):
            return np.array([survey.sign(m, p) for m in stations[str(i)]["axes"]])

        raw = np.array(
            [
                (y(HUB, p) - y(i, q)) / 2
                for i, (p, q) in zip(
                    LEAVES, data["registration"]["mouths"], strict=True
                )
            ]
        )
        d = np.linalg.solve(survey.frame(data, who)[0], raw.T).T
        return d, np.linalg.svd(raw, compute_uv=False)[-1]

    a, sa = vectors(726)
    b, sb = vectors(1049)
    r = survey.exchange(data, 726, 1049)
    np.testing.assert_allclose(
        r.T, survey.exchange(data, 1049, 726), atol=1e-11, rtol=0
    )
    np.testing.assert_allclose(a @ r, b, atol=1e-11, rtol=0)
    trials = data["trials"]
    paired = np.array(trials["balanced_pairs"])
    # Row j measures a change in final leaf probabilities on reversing pair j.
    response = (paired[:, 0, 1, 1:4] - paired[:, 1, 1, 1:4]) / 2
    singles = np.array(trials["single"])
    transition = singles[:, 1, :4]
    velocity = response @ a / 24
    errors = []
    for case in trials["mixtures"]:
        values = np.array(case["read"])
        delta = np.diff(values, axis=0)[0]
        v = delta[1:4] @ a / 3
        w = -delta[4:] @ b / 3
        shift = np.array(case["shift"])
        prediction = (
            np.array(case["knobs"]) @ velocity
            + (shift @ (transition - np.eye(4)))[1:] @ a / 3
        )
        np.testing.assert_allclose(values[0, :4], 0.25 + shift, atol=1e-12, rtol=0)
        errors += [np.linalg.norm(v @ r - w), np.linalg.norm(prediction - v)]
    return {
        "displacements": a.tolist(),
        "second_frame": b.tolist(),
        "frame_change": r.tolist(),
        "gram": (a @ a.T).tolist(),
        "least_raw_singular": [sa, sb],
        "sharp_release": transition[0].tolist(),
        "leaf_response": response.tolist(),
        "per_write": velocity.tolist(),
        "velocity_singular": np.linalg.svd(velocity, compute_uv=False).tolist(),
        "position_singular": np.linalg.svd(a, compute_uv=False).tolist(),
        "largest_prediction_or_frame_error": max(errors),
    }


def run():
    d = {"registration": registration(), "origins": pilots(), "trials": trials()}
    d["analysis"] = decode(d)
    return d


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))

"""Two observers range the same released birth using the carrier pilots and the shared currents."""

import json
from itertools import combinations
from math import sqrt

import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import repair_terms
from ...dynamics import Sector
from . import network, opening
from .registration import HERE, digest

ANCHORS = (0, 1, 2)
SECOND = (4, 3, 2)
SITES = list(combinations(range(5), 2))
ARMS = ("birth", "marked_order", "watched_sites")


def archive():
    source = opening.read()
    trials = json.loads((HERE / "free_pair.json").read_bytes())
    assert trials["opening_sha256"] == digest(opening.FILE)
    for key in ("release", "run", "manifest_sha256", "guide"):
        assert trials[key] == source[key]
    assert trials["blind_sites"] == [list(t) for t in SITES]
    return source, trials


def release(source):
    path = source["guide"]
    ix = np.argsort([row[-1] for row in source["contacts"]])
    edges = [(path[i], path[i + 1]) for i in ix]
    # Before repair the five charges are +1,-3,0,+1,+1 and the field
    # through each outgoing cut is the sum on its left.
    sector = Sector(
        edges,
        dict(zip(path, [1, 4, 5, 1, 1], strict=True)),
        np.array([1, 1, -2, -1])[ix],
    )
    assert sector.exterior == (0,) * 5
    by_guide = [sector.owners.index(owner) for owner in path]
    words = np.array(sector.words)[:, by_guide]
    signals = np.array(sector.fluxes)[:, np.argsort(ix)]
    starts = []
    for coin in (0, 1):
        launch = np.zeros(len(words), complex)
        for term in repair_terms(6, 0, -2):
            if term.collar[0] != coin:
                continue
            k = np.flatnonzero(
                np.all(words == [1, term.left, term.right, 1, 1], axis=1)
            ).item()
            assert list(signals[k]) == [1, term.flux, -2, -1]
            launch[k] += float(term.amplitude)
        assert np.isclose(np.vdot(launch, launch), 0.5)
        starts.append(launch * sqrt(2))
    np.testing.assert_array_equal(*starts)
    return sector, words, signals, starts[0], ix


def return_route(pair):
    """Left contact indices that take the two selected holders to B,C in order."""
    line = list(range(5))
    rest = [i for i in line if i not in pair]
    route = []
    for end, holder in enumerate([rest[0], *pair, *rest[1:]]):
        for k in range(line.index(holder) - 1, end - 1, -1):
            line[k], line[k + 1] = line[k + 1], line[k]
            route.append(k)
    assert tuple(line[1:3]) == pair
    return route


def check_evolution(source, trials):
    sector, words, fields, start, ix = release(source)
    assert len(words) == 20
    assert [sorted(map(int, ix[list(layer)])) for layer in sector.layers] == trials[
        "schedule"
    ]
    loc = np.array(trials["upper_lower"])
    u, v = np.argmax(words == 4, axis=1), np.argmax(words == 5, axis=1)
    order = [int(np.flatnonzero((u == a) & (v == b)).item()) for a, b in loc]
    assert np.array_equal(
        fields[order], np.array(trials["electric_both_ends"])[:, :, 0]
    )
    # On fresh copies read the unordered sites, then return them to
    # B,C by booked full exchanges. Sector.swaps includes electric shifts.
    meters = []
    for a, b in SITES:
        perm = np.arange(len(words))
        for k in return_route((a, b)):
            perm = sector.swaps[np.argsort(ix)[k], perm]
        z = start[perm]
        mask = ((u == a) & (v == b)) | ((v == a) & (u == b))
        np.testing.assert_array_equal(z != 0, mask)
        assert abs(z.sum()) < 1e-14
        meters.append(z)
    labels = np.array([SITES.index(tuple(sorted(p))) for p in zip(u, v, strict=True)])
    pin = labels[:, None] == labels[None, :]
    watched = np.outer(start, start.conj())
    marked = np.diag(abs(start) ** 2).astype(complex)
    layers = [sector.evolve(n, start) for n in range(len(trials["stops"]))]
    unitaries = [expm(-1j * sector._generator(g)) for g in sector.layers]
    for t, row in enumerate(trials["stops"]):
        assert row["write"] == t
        for arm, rho in zip(
            ARMS, [np.outer(layers[t], layers[t].conj()), marked, watched], strict=True
        ):
            assert np.isclose(np.trace(rho), 1)
            np.testing.assert_allclose(
                np.diag(rho).real[order], row[arm]["flux"], atol=2e-13, rtol=0
            )
            odd = [float(np.vdot(z, rho @ z).real) for z in meters]
            np.testing.assert_allclose(odd, row[arm]["odd_joint"], atol=2e-13, rtol=0)
        op = unitaries[t % len(unitaries)]
        watched = op @ (watched * pin) @ op.conj().T
        marked = op @ marked @ op.conj().T


def pilots(source, trials):
    # Construct each bank from its own calibration. Reserve the
    # incidence calculation in free_pair.json for a check on both.
    plus, minus = np.array(network.read()["hand"])
    signed = sqrt(12) * (plus - minus)
    colour = np.array(
        [np.subtract(row["plus"], row["minus"]) for row in network.colour_bank()]
    )
    p, q = np.array(source["contacts"])[:, :2].T
    bank = (signed[p] - signed[q]) / 2
    direct = (colour[p] - colour[q]) / 2
    np.testing.assert_allclose(bank, trials["signed_pilots"], atol=2e-13, rtol=0)
    np.testing.assert_allclose(bank, direct, atol=2e-13, rtol=0)
    hand = np.vstack([np.zeros(12), bank.cumsum(axis=0)])
    sight = np.vstack([-direct[::-1].cumsum(axis=0)[::-1], np.zeros(12)])
    return hand, sight


def receiver_frame(pilots, stations):
    # Calibrate three noncollinear holders without using any pair outputs.
    origin, i, j = stations
    offsets = (pilots - pilots[origin]) / 2
    u = offsets[i] / np.linalg.norm(offsets[i])
    v = offsets[j] - u * (u @ offsets[j])
    assert np.linalg.norm(v) > 0.2
    basis = np.vstack([u, v / np.linalg.norm(v)])
    coords = offsets @ basis.T
    np.testing.assert_allclose(coords @ basis, offsets, atol=3e-13)
    return coords, basis


def locate(stations, range_sq):
    # With the first station at zero, two differences of squared
    # ranges determine the projection. All three fix the positive height.
    assert np.allclose(stations[0], 0)
    rhs = range_sq[0] + np.sum(stations[1:] ** 2, axis=1) - range_sq[1:]
    planar = np.linalg.solve(2 * stations[1:], rhs)
    height_sq = range_sq[0] - planar @ planar
    if height_sq < -1e-11:
        raise ValueError("Ranges rule out a point above the calibrated plane")
    return np.r_[planar, np.sqrt(max(0, height_sq))]


def squared_ranges(pilots):
    # The equal mixture is within one terminal outcome. Averaging over
    # outcomes first would count centre dispersion as part of the height.
    pair = np.array(SITES)
    directed = pilots[None, :, :] - pilots[:, None, :]
    return np.sum(directed[:, pair, :] ** 2, axis=(2, 3)).T / 8


def electric_pair(field):
    assert all(x == -y for x, y in field)
    outward = np.array([0, *[x for x, _ in field], 0])
    charge = np.diff(outward)
    assert sorted(charge) == [-3, 0, 1, 1, 1]
    return tuple(np.flatnonzero(charge != 1).tolist())


def centres(table, fields):
    # Use only the measured currents, the fixed exterior and the
    # independent receiver's two-dimensional anchor calibration.
    i, j = electric_pair(fields)
    return np.r_[(table[i] + table[j]) / 2, np.linalg.norm(table[j] - table[i]) / 2]


def pairwise_distance(pilots, i, j):
    # Compare centre response and the magnitude of half the difference.
    # Keeping its orientation gives a second, discriminating reading.
    x = pilots[list(SITES[i])] / 2
    y = pilots[list(SITES[j])] / 2
    delta = x.mean(axis=0) - y.mean(axis=0)
    z = np.linalg.norm(x[1] - x[0]) / 2
    w = np.linalg.norm(y[1] - y[0]) / 2
    scalar = np.sqrt(delta @ delta + (z - w) ** 2)
    oriented = np.sqrt(min(np.sum((x - order) ** 2) for order in (y, y[::-1])) / 2)
    return float(scalar), float(oriented)


def chart(source, trials):
    first, second = pilots(source, trials)
    a, p = receiver_frame(first, ANCHORS)
    b, q = receiver_frame(second, SECOND)
    cross = p @ q.T
    np.testing.assert_allclose(cross @ cross.T, np.eye(2), atol=1e-12)
    shift = b[ANCHORS[0]]
    np.testing.assert_allclose(a @ cross + shift, b, atol=1e-12)
    rotation = np.eye(3)
    rotation[:2, :2] = cross
    translation = np.r_[shift, 0]
    ranges = squared_ranges(first)
    x = np.array([locate(a[list(ANCHORS)], r[list(ANCHORS)]) for r in ranges])
    back = np.sum(
        (x[:, None, :] - np.column_stack([a, np.zeros(5)])[None, :, :]) ** 2, axis=2
    )
    np.testing.assert_allclose(back, ranges, atol=2e-12)
    y = np.zeros_like(x)
    for order, field in zip(
        trials["upper_lower"], trials["electric_both_ends"], strict=True
    ):
        k = SITES.index(tuple(sorted(order)))
        assert SITES[k] == electric_pair(field)
        y[k] = centres(b, field)
    errors = x @ rotation + translation - y
    assert abs(errors).max() < 2e-12
    oriented = []
    distances = []
    for i, j in combinations(range(10), 2):
        scalar, full = pairwise_distance(second, i, j)
        assert abs(scalar - np.linalg.norm(x[i] - x[j])) < 1e-11
        assert scalar <= full + 1e-11
        distances.append(scalar)
        if abs(scalar - full) > 1e-9:
            oriented.append([i, j])
    f = SITES.index((1, 2))
    g = SITES.index((0, 3))
    indices = [SITES.index(pair) for pair in ((0, 3), (0, 2), (0, 4))]
    displacements = x[indices] - x[f]
    np.testing.assert_allclose(displacements @ rotation, y[indices] - y[f], atol=2e-12)
    return {
        "anchors_A": list(ANCHORS),
        "anchors_B": list(SECOND),
        "receiver_A": a.tolist(),
        "receiver_B": b.tolist(),
        "to_B_rotation": rotation.tolist(),
        "to_B_translation": translation.tolist(),
        "max_alignment_error": float(abs(errors).max()),
        "max_station_error_squared_range": float(abs(back - ranges).max()),
        "outcomes": [
            {
                "weak": list(pair),
                "squared_ranges": r.tolist(),
                "position_A": xx.tolist(),
                "position_B": yy.tolist(),
                "change_per_write_at_three": ((xx - x[f]) / 3).tolist()
                if k in indices
                else None,
            }
            for k, (pair, r, xx, yy) in enumerate(zip(SITES, ranges, x, y, strict=True))
        ],
        "least_separation": min(distances),
        "height_only": list(pairwise_distance(second, f, g)),
        "different_bearing_cost": len(oriented),
        "volume_determinant": float(abs(np.linalg.det(displacements))),
    }


def report(trials, row, arm):
    ids = np.array(
        [SITES.index(electric_pair(f)) for f in trials["electric_both_ends"]]
    )
    p = np.array(row[arm]["flux"])
    # The first holder can make this read using just its signed
    # flux on the leftmost link. Its other exterior readings are fixed.
    local = np.array(trials["electric_both_ends"])[:, 0, 0]
    blind = np.bincount(ids, weights=p, minlength=len(SITES))
    odd = np.array(row[arm]["odd_joint"])
    assert np.all(odd >= -1e-12) and np.all(odd <= blind + 1e-12)
    return {
        "sites": blind.tolist(),
        "wide": float(blind[2]),
        "narrow": float(blind[4]),
        "left_reads_negative": float(p[local == -3].sum()),
        "odd_total": float(odd.sum()),
        "odd_given_wide": float(odd[2] / blind[2]) if blind[2] > 1e-12 else None,
    }


def histories(trials, model):
    # Which earlier blind sightings does a final record settle? Include
    # every move on each active contact, including staying on the spot.
    schedule = trials["schedule"]
    paths = {(1, 2): [(1, 2)]}
    for tick in range(1, 6):
        future = {}
        clash = []
        for before, path in paths.items():
            reachable = {before}
            for j in schedule[(tick - 1) % len(schedule)]:
                for occupied in tuple(reachable):
                    moved = tuple(
                        sorted(
                            j + 1 if i == j else j if i == j + 1 else i
                            for i in occupied
                        )
                    )
                    reachable.add(moved)
            for after in sorted(reachable):
                if after in future:
                    clash.append([future[after][-2], before, after])
                future[after] = [*path, after]
        if clash:
            assert tick == 5
            break
        paths = future
    assert tick == 5 and clash
    chart = model["chart"]
    result = []
    for last, path in paths.items():
        indices = [SITES.index(pair) for pair in path]
        a, b = [
            np.array([chart["outcomes"][i][key] for i in indices])
            for key in ("position_A", "position_B")
        ]
        v = np.diff(a, axis=0)
        np.testing.assert_allclose(
            v @ chart["to_B_rotation"], np.diff(b, axis=0), atol=2e-12, rtol=0
        )
        result.append(
            {
                "through_four": [list(r) for r in path],
                "probability": model["writes"][4]["birth"]["sites"][SITES.index(last)],
                "velocities_A": v.tolist(),
            }
        )
    assert min(row["probability"] for row in result) > 0.06
    assert np.isclose(sum(row["probability"] for row in result), 1)
    return {"histories": result, "first_merge_at_five": [list(p) for p in clash[0]]}


def alignment_loss(source):
    sector, words, _, _, _ = release(source)
    aligned = np.array(
        [tuple(np.flatnonzero(w >= 4)) in ((0, 2), (1, 3)) for w in words]
    )
    matrix = np.column_stack(
        [sector.evolve(1, u)[~aligned] for u in np.eye(len(words))[aligned]]
    )
    gram = matrix.conj().T @ matrix
    np.testing.assert_allclose(gram, np.diag(np.diag(gram)), atol=1e-13)
    return np.linalg.eigvalsh(gram).tolist()


def fifth_test(source, trials, model):
    # Use the terminal pairs alone. The single-holder stations play
    # no role in this Euclidean consistency check.
    _, bank = pilots(source, trials)
    costs = np.zeros((2, 10, 10))
    for i, j in combinations(range(len(SITES)), 2):
        costs[:, i, j] = costs[:, j, i] = np.square(pairwise_distance(bank, i, j))
    spectra = []
    for t in range(2, 6):
        eligible = np.flatnonzero(model["writes"][t]["birth"]["sites"])
        grams = []
        for ca in costs:
            d = ca[np.ix_(eligible, eligible)]
            g = (d[:, :1] + d[:1, :] - d) / 2
            grams.append(np.linalg.eigvalsh(g).tolist())
        spectra.append(
            {"write": t, "centre_and_size": grams[0], "individual_matching": grams[1]}
        )
    ids = [SITES.index(pair) for pair in ((0, 2), (1, 3), (0, 3), (1, 2), (3, 4))]
    return {
        "witness": [list(SITES[i]) for i in ids],
        "matched_squared": costs[1][np.ix_(ids, ids)].tolist(),
        "probabilities": [model["writes"][5]["birth"]["sites"][i] for i in ids],
        "gram_spectra": spectra,
    }


def run():
    source, trials = archive()
    check_evolution(source, trials)
    rows = [{arm: report(trials, row, arm) for arm in ARMS} for row in trials["stops"]]
    result = {
        "guide": source["guide"],
        "chronology": source["first_at_0"],
        "return_to_BC": [
            {"sites": list(pair), "booked_edges": return_route(pair)} for pair in SITES
        ],
        "chart": chart(source, trials),
        "writes": rows,
        "loss_probabilities": alignment_loss(source),
    }
    result.update(histories(trials, result))
    result["fifth_test"] = fifth_test(source, trials, result)
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))

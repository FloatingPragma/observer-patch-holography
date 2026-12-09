"""Two additional, port-disjoint clock stations exercise geometry held out of the four-station survey."""

import argparse
from fractions import Fraction
from itertools import combinations, permutations, product
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import sympy as sp

from ...row_26.tagged_mass_response import rim_optics
from ...row_26.tagged_mass_response.proper_ball import clock_survey as survey

HERE = Path(__file__).resolve().parent

STATIONS = dict(
    survey.STATIONS,
    **{"40": (1, (40, 228), 0), "203": (0, (203, 200), 3), "55": (2, (55, 53), 2)},
)
ORDER = ["52", "248", "43", "40", "203", "55"]


def archive_fixture(archive):
    with patch.object(rim_optics, "ARCHIVE", archive):
        faces, link_readings, keys, _ = rim_optics.load_faces()
    folder = archive / survey.RELEASE / "observations" / survey.RUN
    n = json.loads((folder / "manifest.json").read_bytes())["owners"]
    electric = np.memmap(
        folder / "material/electric.i8", mode="r", dtype="i1", shape=(n, 8)
    )
    rows = np.memmap(folder / "material/rows.u8", mode="r", dtype="u1", shape=(n, 48))
    stocks = {}
    outlets = [x[1] for x in STATIONS.values()]
    assert len(set().union(*map(set, outlets))) == 2 * len(outlets)
    for u in (site for pair in outlets for site in pair):
        load, charge = int(rows[u, 1]), int(electric[u, 6])
        if load == 0:
            assert u == 53 and charge == 0
            stocks[u] = 0
        else:
            assert load == 1
            stocks[u] = {-3: 5, 0: 4, 1: 1}[charge]
    # The choice among the colour labels never enters this launch calibration.
    for u, v in outlets:
        for p in (1, 2, 3) if stocks[u] == 1 else (stocks[u],):
            for q in (1, 2, 3) if stocks[v] == 1 else (stocks[v],):
                assert (
                    survey.swap_term(p, q).flux
                    == survey.swap_term(stocks[u], stocks[v]).flux
                    != 0
                )
    return dict(
        run=survey.RUN,
        release=survey.RELEASE,
        manifest_sha256=survey.MANIFEST,
        faces=faces,
        electric=[[i, j, int(link_readings[i, j])] for i, j in sorted(link_readings)],
        owner_keys=keys,
        stocks={str(u): v for u, v in sorted(stocks.items())},
    )


def channel_map(faces):
    edge = lambda a, b: (a, b) if a < b else (b, a)
    boundary = [list(zip(f, f[1:] + f[:1])) for f in faces]
    seams = sorted({edge(a, b) for face in boundary for a, b in face})
    incidence = sp.zeros(len(seams), len(faces))
    for k, face in enumerate(boundary):
        for a, b in face:
            incidence[seams.index(edge(a, b)), k] = 1 if a < b else -1
    assert incidence.T * incidence == sp.Matrix([[6, -1, 0], [-1, 6, -1], [0, -1, 6]])
    taps = {}
    for owner, (index, (a, b), _) in STATIONS.items():
        column = incidence[seams.index(edge(a, b)), :] * (1 if a < b else -1)
        assert [i for i, y in enumerate(column) if y] == [index]
        taps[owner] = (index, int(column[index]))
    return taps


def acquire(fixture):
    deposited = json.loads((rim_optics.HERE / "rim-optics.json").read_bytes())
    for key in ("release", "run", "manifest_sha256", "faces"):
        assert fixture[key] == deposited[key]
    assert fixture["owner_keys"] == deposited["offsets_for_native_rows"]
    assert deposited["component"] == 79044077650042
    faces, keys = fixture["faces"], fixture["owner_keys"]
    electric = {(a, b): v for a, b, v in fixture["electric"]}
    assert len(electric) == len(fixture["electric"]) and all(u < v for u, v in electric)
    taps = channel_map(faces)
    original = {int(u): s for u, s in fixture["stocks"].items()}
    assert (
        original[52] == 4
        and original[40] == 5
        and original[53] == 0
        and original[55] == 1
    )
    swapped = dict(original)
    swapped[52], swapped[40] = swapped[40], swapped[52]
    changed = dict(electric)
    changed[tuple(sorted(survey.SOURCE))] = -survey.swap_term(4, 5, 3).flux
    assert sum(
        Fraction(electric[e] ** 2 - changed[e] ** 2, 18) for e in changed
    ) == Fraction(1, 2)
    marks = survey.clock_decoder()
    table = {}
    trials = []
    for arm, flux, stock in [
        ("original", electric, original),
        ("exchanged", changed, swapped),
    ]:
        for sender, receiver in permutations(ORDER, 2):
            for delay in (0, 3):
                read = survey.transfer(
                    faces, flux, stock, sender, receiver, delay, marks
                )
                distance = Fraction(read["return_mark"] - read["send"], 2)
                assert distance.denominator == 1 and distance > 0
                pair = tuple(sorted([sender, receiver]))
                assert table.setdefault(pair, int(distance)) == distance
                assert read["send"] == STATIONS[sender][2] + delay
                assert read["reception"] == STATIONS[receiver][2] + delay + distance
                i, sign_i = taps[sender]
                j, sign_j = taps[receiver]
                assert distance == 1 + abs(i - j)
                gain = Fraction(read["incident_flux_thirds"]) / Fraction(
                    read["launch_current_thirds"]
                )
                assert gain == Fraction(-sign_i * sign_j, 9 ** (1 + abs(i - j)))
                trials.append(
                    [
                        arm,
                        sender,
                        receiver,
                        delay,
                        read["send"],
                        read["reception"],
                        read["return_mark"],
                        read["launch_current_thirds"],
                        read["incident_flux_thirds"],
                    ]
                )
    blocked = survey.transfer(
        faces, electric, original, "203", "55", 0, marks, shutter=True
    )
    assert blocked["reception"] is None and blocked["return_mark"] is None
    dist = [
        [0 if a == b else table[tuple(sorted([a, b]))] for b in ORDER] for a in ORDER
    ]
    return {
        "release": survey.RELEASE,
        "run": survey.RUN,
        "manifest_sha256": survey.MANIFEST,
        "formation": 79044077650042,
        "owner_ids": {s: keys[s] for s in ORDER},
        "face_indices_and_oriented_taps": taps,
        "outlets": {s: STATIONS[s][1] for s in ORDER},
        "station_order": ORDER,
        "half_round_trips": dist,
        "trial_columns": [
            "opening",
            "sender",
            "receiver",
            "local_delay",
            "send_mark",
            "receive_mark",
            "return_mark",
            "launch_thirds",
            "first_received_thirds",
        ],
        "trials": trials,
        "middle_face_closed_203_to_55": blocked,
    }


def gram_check(dist):
    # Test all vertices of the independent squared-distance box using integer arithmetic.
    # Times may err by 1/24. A local change in the optical scale adds at most 3/32.
    scale = 96
    pairs = tuple(combinations(range(5), 2))
    floors = None
    for settings in product([False, True], repeat=len(pairs)):
        d2 = [[0] * 5 for _ in range(5)]
        for (i, j), high in zip(pairs, settings, strict=True):
            length = scale * dist[i, j] + (13 if high else -4)
            d2[i][j] = d2[j][i] = length**2
        gram = sp.Matrix(
            4, 4, lambda i, j: d2[0][i + 1] + d2[0][j + 1] - d2[i + 1][j + 1]
        )
        minors = [gram[:k, :k].det(method="domain-ge") for k in range(1, 5)]
        assert all(d > 0 for d in minors)
        floors = (
            minors
            if floors is None
            else list(map(min, zip(floors, minors, strict=True)))
        )
    plain = sp.Matrix(
        4,
        4,
        lambda i, j: (
            dist[0, i + 1] ** 2 + dist[0, j + 1] ** 2 - dist[i + 1, j + 1] ** 2
        )
        / 2,
    )
    assert plain.det() == sp.Rational(201, 16)
    return [str(Fraction(v, (2 * scale**2) ** k)) for k, v in enumerate(floors, 1)]


def space_form(dist):
    x = sp.symbols("x")
    cosines = dist.applyfunc(lambda d: sp.chebyshevt(d, x))
    fit = cosines[:5, :5]
    quartic = 48 * x**4 + 56 * x**3 - 8 * x**2 - 24 * x - 5
    assert sp.factor(fit.det(method="domain-ge")) == (x - 1) ** 4 * (2 * x + 1) * quartic
    roots = sp.polys.polytools.intervals(quartic, eps=sp.Rational(1, 10**8))
    # A sphere with distances up to 3 has x=cos(sqrt(K)) >= 1/2.
    # The hyperbolic x=cosh(sqrt(-K)) is strictly greater than 1.
    assert len(roots) == 2 and roots[0][0][1] < 0
    (lo, hi), multiplicity = roots[1]
    assert sp.Rational(65, 100) < lo < hi < sp.Rational(651, 1000) and multiplicity == 1
    indices = [0, 3, 1, 4]
    sub = fit.extract(indices, indices)
    minor_polys = [sp.factor(sub[:k, :k].det(method="domain-ge")) for k in range(1, 5)]
    for k, polynomial in enumerate(minor_polys, 1):
        assert polynomial.subs(x, lo) > 0
        assert sp.Poly(polynomial, x).count_roots(lo, hi) == 0
    # Positive definite four-anchor block and zero Schur complement give rank four PSD.
    # Both the test observer 55 and station 43 have identical cosine readings to all four anchors.
    assert dist[5, 2] == 1 and [dist[5, i] for i in indices] == [
        dist[2, i] for i in indices
    ]
    return {
        "cosine_quartic": str(quartic),
        "cosine_interval": [str(lo), str(hi)],
        "independent_anchor_order": [ORDER[i] for i in indices],
        "orientation_free_55_to_43_prediction": 0,
        "held_half_round_trip": int(dist[5, 2]),
    }


def run(fixture):
    with patch.object(survey, "STATIONS", STATIONS):
        result = acquire(fixture)
    distances = sp.Matrix(result["half_round_trips"])
    result["minimum_corrected_gram_minors"] = gram_check(distances)
    result["constant_curvature_calibration"] = space_form(distances)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The verifier uses assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--archive",
        type=Path,
        metavar="ROOT",
        help="independently recover the aperture from a local Reciprocal Seam archive",
    )
    cli.add_argument(
        "--record",
        action="store_true",
        help="regenerate both receipts from --archive ROOT",
    )
    args = cli.parse_args()
    if args.record and args.archive is None:
        cli.error("--record requires --archive ROOT")
    fixture_file = HERE / "source.json"
    fixture = (
        archive_fixture(args.archive)
        if args.archive
        else json.loads(fixture_file.read_bytes())
    )
    obj = run(fixture)
    for path, data in ((fixture_file, fixture), (HERE / "records.json", obj)):
        serialized = json.dumps(data, indent=2) + "\n"
        if args.record:
            path.write_text(serialized)
        elif serialized != path.read_text():
            raise ValueError(f"Regenerated reading differs from {path.name}")
    print(obj["owner_ids"], obj["half_round_trips"])
    print(
        "120 reciprocal trials; corrected Gram determinants:",
        obj["minimum_corrected_gram_minors"],
    )
    print(obj["constant_curvature_calibration"])

"""Independent transfer formula, archive identity and pulse checks."""

import json
from math import cos, hypot, sin, pi
from cmath import exp
import numpy as np
from . import transfer as t, relay as r, quiet_stars as quiet

DOC = json.loads(t.OUT.read_bytes())
DATA = json.loads(r.OUT.read_bytes())


def test_native_six_and_archived_orders():
    # No absolute field of the six is read from the archive.
    want = json.loads(quiet.OUT.read_text())
    assert json.loads(json.dumps(t.read())) == DOC
    assert want["strict"]["contacts"] == DOC["strict"] == 218
    assert sum(map(sum, DOC["calendars"])) == 136
    assert len(DOC["selections"]) == 19
    for a, b in zip(
        DOC["selections"],
        sorted(want["strict_middle"], key=lambda a: a["sites"]),
        strict=True,
    ):
        assert a["sites"] == b["sites"]
        assert a["archived_charges"] == b["charges"]
        assert a["ranks"] == [b["depths"][i] for i in (1, 3, 0, 2, 4)]
        assert a["archived_charges"] != [-3, 1, 1, 1, 0, 0]
        assert all(i != j for i, j in zip(*a["midpoint"], strict=True))
    for row, template in zip(DATA["cases"], want["matches"], strict=True):
        ids = template["sites"]
        reverse = template["stocks"] == "CLVVCC"
        order = (1, 0, 4, 5, 2, 3) if reverse else range(6)
        assert row["sites"] == [ids[i] for i in order]
        for edge, priority, flux in zip(t.EDGES, row["ranks"], t.INITIAL, strict=True):
            u, v = (order[i] for i in edge)
            j = want["edges"].index(sorted([u, v]))
            assert template["depths"][j] == priority
            assert template["zero_exterior_flux"][j] == flux * (1 if u < v else -1)


def test_two_paths_on_the_three_visit_guide():
    # Local two-word factors, including the idle prices in the total phase.
    chi = 1 / 108
    g = pi / 4

    def stay(d):
        w = hypot(g, d * chi)
        return cos(w) - 1j * chi * d * sin(w) / w

    def hop(d):
        w = hypot(g, d * chi)
        return 1j * g * sin(w) / w

    a = (
        exp(-1j * (10 * g + 60 * chi))
        * stay(-4)
        * stay(0.5) ** 2
        * hop(0.5) ** 3
        * hop(1.5) ** 2
        * hop(4.5)
        * hop(4)
    )
    assert abs(a - complex(*DOC["arm"]) / t.UNIT) < 1e-12
    for j, p in enumerate(DOC["pulse"]):
        assert abs(p / t.UNIT - 4 * abs(a) ** 2 * cos(j * pi / 4) ** 2) < 1e-12
    for k, values in DOC["recorded"].items():
        loss = 1 if k in ("absolute", "electric") else 0.5
        assert (
            abs(
                sum(x["mark_and_arrive"] for x in values) / t.UNIT
                - 4 * loss * abs(a) ** 2
            )
            < 1e-12
        )


def test_two_quiet_copies_and_no_mark():
    assert json.loads(json.dumps(r.read())) == DATA
    one, two = DATA["cases"]
    for row in DATA["cases"]:
        link = row["unused_link"]
        assert link["marked_arrival"] == row["read"]
        assert link["inverted_arrival"] == row["phases"][4]
        assert max(link["yes"]) == min(link["yes"])
        assert all(not any(hit[1:2]) for hit in row["steps"][:-1])
        assert link["visits"][0]["contrast"] == [0] * 5
    for j, values in enumerate(one["phases"]):
        assert len(set(values)) == 1
        assert abs(values[0] - one["phases"][0][0] * cos(pi * j / 8) ** 2) < 1
    assert one["answers"][0]["amplitude"] == one["answers"][1]["amplitude"]
    assert one["answers"][0]["value"] == -6 and one["answers"][1]["value"] == 6
    for row, k, sgn in ((one, 2, 1), (two, 1, -1)):
        change = np.asarray(row["unused_link"]["visits"][k]["contrast"]) / t.UNIT
        assert change[1] * sgn < -0.067 and change[2] * sgn > 0.094


def test_independent_calibration_of_pair_sign():
    def prob(j):
        w = hypot(pi / 4, j / 216)
        return (pi / 4 * sin(w) / w) ** 2

    p = prob(1)
    m = prob(8) * prob(3) ** 2 * prob(9) * (p * (1 - p)) ** 3
    factor = 1 / (2 * (1 - p))
    row = DATA["cases"][1]
    a, b = [np.array(x["amplitude"]) @ [1, 1j] / t.UNIT for x in row["answers"]]
    assert abs(abs(a[5]) ** 2 - m) < 1e-12
    assert (
        abs(b[4] - (1 + 1j) * factor * a[5]) < 2e-12 and abs(b[5] - 1j * b[4]) < 1e-12
    )
    assert 0.9999925 < factor < 0.9999926
    for j, v in enumerate(row["phases"]):
        z = (1 + 1j) * factor * exp(1j * pi * j / 4)
        even = m * abs(1 + z * (1j + 1)) ** 2
        odd = m * abs(1 + z * (1j - 1)) ** 2
        assert (
            max(
                abs(
                    np.array(v) / t.UNIT
                    - [(even + odd) / 2, even, odd, min(even, odd), max(even, odd)]
                )
            )
            < 1e-12
        )
    assert np.max(abs(np.array(row["read"]) / t.UNIT - m * (1 + 4 * factor**2))) < 1e-12


def test_scope_of_the_face_detector():
    # Every distinct charge layout once. No spectator or face dynamics.
    from itertools import permutations

    charges = np.array(sorted(set(permutations([-3, 1, 1, 1, 0, 0]))))
    a, b, c, d, e, f = charges.T
    flux = np.stack([-c, -e, a + c + d, -d, -f], axis=1)
    compact = np.sum(flux**2, axis=1) == 3
    assert compact.sum() == 2
    for row, faces in zip(DATA["cases"], [(1416, 1410), (1540, 1542)], strict=True):
        pair = flux @ np.array([row["faces"][str(f)] for f in faces]).T
        assert np.array_equal(~pair.any(axis=1), compact)
        assert (pair == 0).sum(axis=0).tolist() == [8, 8]
    rival = next(t for t in DOC["selections"] if t["sites"][0] == 2492)
    curl = flux @ np.array(list(rival["faces"].values())).T
    assert (~curl.any(axis=1)).sum() == 4
    assert [-1, 0, -1, 3, 0] in flux[~curl.any(axis=1)].tolist()


def test_mark_probability_and_electric_work():
    def p(j):
        w = hypot(pi / 4, j / 216)
        return (pi / 4 * sin(w) / w) ** 2

    x, q, u = p(8), p(1), p(3)
    for row, expected in zip(
        DATA["cases"], ((1 - x) ** 2 * ((1 - q) * x + q * u), (1 - q) * q), strict=True
    ):
        link = row["unused_link"]
        assert np.max(abs(np.array(link["yes"]) / t.UNIT - expected)) < 1e-12
        for visit in link["visits"]:
            assert (
                max(
                    abs(
                        np.array(visit["blank"][:3])
                        + visit["contrast"][:3]
                        - visit["marked"][:3]
                    )
                )
                <= 1
            )


def test_one_timing_for_both_inputs():
    # Apply an electric-square phase at terminal count boundaries on fresh copies.
    # Endpoint tests include every colour ordering, not only the two sign controls.
    for case, total, sensitivity in zip(DATA["cases"], (81, 74), (-8, 1), strict=True):
        s, give, take, f, u = r.prepare(case["ranks"])
        alpha = 7 * pi / 8
        z = np.eye(len(s.words))[:, give]
        q = (f * f).sum(axis=1)
        cols = np.stack([z] * 5, axis=-1)
        for count in range(1, case["arrival"] + 1):
            weights = np.array([0, 1, count == 4, int(count == 3) - int(count == 5), 0])
            cols = (u[(count - 1) % 4] @ cols.reshape(len(f), -1)).reshape(cols.shape)
            cols *= np.exp(1j * alpha * q[:, None, None] * weights)
            if count == 4:
                k = f @ case["faces"][str(case["sensor"])]
                yes = k == case["answers"][1]["value"]
                cols[yes, :, 4] *= exp(1j * alpha * sensitivity)
        blank, uniform, middle, contrast, local = cols[take].transpose(2, 0, 1)
        square = sum(a * a for a in case["answers"][0]["field"])
        assert np.linalg.norm(uniform - exp(1j * alpha * total) * blank) < 1e-12
        assert np.linalg.norm(middle - exp(1j * alpha * square) * blank) < 1e-12
        assert (
            np.linalg.norm(contrast.conj().T @ contrast - local.conj().T @ local)
            < 1e-12
        )

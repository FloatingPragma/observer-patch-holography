"""Independent finite checks. Reads the deposited record and uses the carrier only for labelled axes."""
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from model.executable_model import carrier


HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "results.json").read_text())
EYE = np.eye(3)


def test_exact_projector_gram_and_tight_bound():
    home = np.zeros((27, 3), int)
    link = np.zeros((27, 3), int)
    for n, (m, h, l) in enumerate(product(range(3), repeat=3)):
        home[n, l] = int(m == h)
        link[n, h] = int(m == l)
    p, q = home @ home.T, link @ link.T
    np.testing.assert_array_equal(home.T @ home, 3 * np.eye(3, dtype=int))
    np.testing.assert_array_equal(link.T @ link, 3 * np.eye(3, dtype=int))
    np.testing.assert_array_equal(home.T @ link, np.eye(3, dtype=int))
    np.testing.assert_array_equal(q @ p @ q, q)
    np.testing.assert_array_equal(p @ q @ p, p)
    # A unit vector attaining the upper envelope at intermediate fidelities.
    x = link[:, 0] / np.sqrt(3)
    v, w = p @ x / 3, x - p @ x / 3
    for f in (1/9, .5, .995, 1.):
        psi = np.sqrt(f) * v / np.linalg.norm(v) + np.sqrt(1-f) * w / np.linalg.norm(w)
        assert abs(psi @ p @ psi / 3 - f) < 1e-12
        bound = (np.sqrt(f) / 3 + np.sqrt(1 - f) * np.sqrt(8) / 3)**2
        assert abs(psi @ q @ psi / 3 - bound) < 1e-12


def rotate(edge, sector, active=True):
    if not active:
        return EYE
    coords, edges = carrier.icosahedron_from_coordinates()
    labelled = coords[carrier.isomorphism(carrier.CELL_SEAMS, edges)]
    if sector == 1:
        phi = (1 + np.sqrt(5)) / 2
        labelled = np.where(abs(labelled) > 1, np.sign(labelled) * (1 - phi), labelled)
    u, v = labelled[np.array(edge) % 12]
    a = -(np.pi / 5) * (np.sqrt(2) * (u + v) / 4 + np.cross(u, v) / 4)
    theta = np.linalg.norm(a)
    x, y, z = a / theta
    skew = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return EYE + np.sin(theta) * skew + (1 - np.cos(theta)) * (skew @ skew)


def act(tensor, matrix, index):
    return np.moveaxis(np.tensordot(matrix, tensor, axes=(1, index)), 0, index)


def first_service(arm, sign, hold_count):
    # Complete stocks at departure, receiver, home reference, near and far
    # ends of the optional dimer. The last, unread dimer removes no outcomes.
    v = np.zeros((6, 6, 3, 3, 3), complex)
    for h, x in product(range(3), repeat=2):
        v[3 + h, 0, h, x, x] = 1/3
    if arm == "pair_exchange":
        v[3:] = v[3:].swapaxes(0, 3).copy()
    post = (v + sign * v.swapaxes(0, 1)) / 2
    stay, arrive = post[3:, :3], post[:3, 3:]
    assert abs(np.vdot(stay, stay) - .25) < 1e-13
    assert abs(np.vdot(arrive, arrive) - .25) < 1e-13
    near = rotate((0, 1), 0, sign == -1)
    far = rotate((0, 1), 1, sign == -1)
    rotated = act(act(2 * arrive, near, 0), far, 1)
    hold = np.linalg.matrix_power(rotate((1, 0), 1), hold_count)
    logical = far.T @ hold @ far
    rotated = act(rotated, hold, 1)
    if arm == "returned_blank":
        rotated = act(rotated, near @ logical.conj() @ near.T, 0)
    else:
        rotated = act(rotated, logical.conj(), 4)
    indices = np.array(list(product(range(3), repeat=2)))
    root = np.exp(2j*np.pi/3)
    bases = [EYE] + [
        (root ** (a * indices[:, 0]**2 + indices[:, 0] * indices[:, 1])).reshape(3, 3)
        / np.sqrt(3) for a in range(3)]
    tables = []
    for basis in bases:
        out = act(act(rotated, (far @ basis).conj().T, 1), basis.T, 2)
        if arm == "returned_blank":
            out = act(out, (near @ basis.conj()).conj().T, 0)
            tables.append((abs(out)**2).sum(axis=(3, 4)).transpose(1, 2, 0))
        else:
            out = act(out, basis.T, 4)
            tables.append((abs(out)**2).sum(axis=(0, 3)))
    return np.array(tables)


def test_full_native_and_changed_one_edge_outputs():
    for row in DATA["panels"][0]["readings"]:
        calculated = sum(first_service(row["arm"], sign, row["local_active_bookings"])
                         for sign in (-1, 1)) / 2
        np.testing.assert_allclose(calculated, row["conditional_tables_M_H_L"],
                                   rtol=0., atol=6e-13)


def test_all_holds_distances_and_mixed_ratios():
    returns = {}
    board = carrier.federation(0)
    distances = {0: 0}
    pending = [0]
    for source in pending:
        for dest in board.neighbours[source]:
            if dest not in distances:
                distances[dest] = distances[source] + 1
                pending.append(dest)
    for panel in DATA["panels"]:
        d = panel["distance"]
        assert distances[panel["site"]] == d
        entries = panel["dispositions_word_site_status_probability"]
        assert sum(Fraction(r[3]) for r in entries) == 1
        arrivals = sum(Fraction(r[3]) for r in entries if r[2] == "arrived")
        assert arrivals == Fraction(1, 2**d)
        turn = rotate(panel["hold_seam"], 1)
        for row in panel["readings"]:
            n = row["local_active_bookings"]
            tables = np.asarray(row["conditional_tables_M_H_L"])
            assert tables.shape == (4, 3, 3, 3)
            np.testing.assert_allclose(tables.sum(axis=(1, 2, 3)), 1, rtol=0., atol=1e-11)
            home = (sum(t[m, m, :].sum() for t in tables for m in range(3)) - 1) / 3
            trail = (sum(t[m, :, m].sum() for t in tables for m in range(3)) - 1) / 3
            expected = np.trace(np.linalg.matrix_power(turn, n))**2 / 9
            target = (1/9, 1) if row["arm"] == "pair_exchange" else (expected, 1/9)
            np.testing.assert_allclose([home, trail], target, rtol=0., atol=6e-12)
            if row["arm"] == "returned_blank":
                returns[d, n] = float(arrivals) * home
    for (a, b), (n, m) in product(combinations(range(1, 5), 2), combinations((0, 1, 3, 7), 2)):
        ratio = returns[b, n] * returns[a, m] / (returns[a, n] * returns[b, m])
        assert abs(ratio - 1) < 5e-9


def test_prior_counts_and_decoder_bounds():
    archive = json.loads((HERE.parents[1] / "stock_transport" / "results.json").read_text())
    for panel in DATA["panels"]:
        depth = str(panel["distance"])
        for row, lab in zip(panel["prior_counts_and_propagated_bounds"], archive["labs"], strict=True):
            source = lab["propagation"][depth]["retained"]
            banks = source["basis_banks"]
            assert all(bank["matched"] == bank["arrivals"] for bank in banks)
            assert row["same_and_arrived_per_basis"] == [[b["matched"], b["arrivals"]] for b in banks]
            # With all successes the one-sided Clopper–Pearson limit is t^(1/n).
            t = .01 / (2 * 32768)
            f = (sum(t ** (1/b["arrivals"]) for b in banks) - 1) / 3
            upper = (np.sqrt(f/9) + np.sqrt(8*(1-f)/9))**2
            assert abs(row["home_fidelity_lower"] - f) < 6e-13
            assert abs(row["any_trail_decoder_fidelity_upper"] - upper) < 1e-12
